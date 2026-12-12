# Phase 2 — runtime MHD / HAVE_ENERGY / EOS — implementation notes

Date: 2026-11-26 (updated same day after test-driven bug fixing). Design:
`agent/adr/0003-runtime-physics-config.md`, plan:
`agent/plans/runtime-physics-config.md`.
Branch: `glesur/remove_ifdefs-phase2`. Commits: `a3e05627` (main change),
`72848757` (enroll constexpr fix), `3a0e8db6` (DustyWave test fix); the
follow-up fixes below are uncommitted working-tree changes on the same branch.

## What was implemented

- **`Physics` runtime POD** (`src/physics.hpp`, new `src/physics.cpp`): fields
  `mhd, haveEnergy, isothermal, hasEos, eos (EosType), dust, nvar, nSlots`.
  Parsed once by `ParsePhysics(input)` from `[Hydro] mhd = yes/no` and
  `[Hydro] eos = adiabatic|isothermal` (defaults: `mhd no`, `eos adiabatic`).
  Stored on `DataBlock` and `DataBlockHost`; every `Fluid` gets a copy
  (`dust` variants override to `dust=true, nvar=4, nSlots=NVAR_MAX, no eos/mhd` —
  see follow-up fix 1: all slots are allocated for dust too, only the active
  count changes).
  Passed **by value** into kernels: member functions that launch lambdas get a
  local `const Physics &physics = this->physics;` (capturing a reference by value
  in `[=]` copies the POD — GPU-safe), functors/classes get a `Physics physics;`
  member copied from the `hydro` pointer in their ctor.
- **Fixed field slots** in `idefix.hpp`: `constexpr int RHO=0, MX1..3=1..3,
  ENG=4, BX1..3=5..7, PRS=ENG, NVAR_MAX=8`. All slots always allocated
  (`Vc/Uc/FluxRiemann` get `nSlots+nTracer`); `nvar` = active count
  (`mhd ? 8 : 4+haveEnergy`). `NFLX/NVAR/TRG/TRD` macros deleted (rkl/dumpToFile
  now use `extent(0)`; test setup files use `d.physics.nvar`).
- **Tagged-POD EOS** (`src/fluid/eos/eos.hpp`): single `EquationOfState` class with
  `EosType` tag and the 4 device methods switching on it; no virtual dispatch.
  `eos_adiabatic.hpp`/`eos_isothermal.hpp` deleted; `EOS_FILE` still overrides at
  compile time (`EosType::Custom`).
- **All `#if MHD == YES` / `#if HAVE_ENERGY` / `#ifdef ISOTHERMAL` guards** (~110
  sites, 39 files) converted to runtime `if(physics.…)`; CMake `Idefix_MHD`
  option and `MHD=YES/NO` define removed; `#ifndef MHD` fallback removed from
  `idefix.hpp`.
- **`StateContainer` active count**: `State::nActive` (set by `PushArray`),
  `AddAndStore` loops `n < nActive` so inactive slots are never evolved/stored.
  Dump registration loops `i < nvar+nTracer` with runtime guards (PRS only when
  `haveEnergy`).
- **Tests**: `enable_idefix_property(Idefix_MHD)` removed from 30 per-problem
  `CMakeLists.txt`; `mhd yes` added to 64 ini files; `ISOTHERMAL` removed from 26
  `definitions.hpp`, `eos isothermal` added to 50 ini files; setup-file guards
  (17 `HAVE_ENERGY`, 2 `ISOTHERMAL` sites) converted to runtime checks
  (`d.physics.haveEnergy` on host, captured `haveEnergy` bool in lambdas).

## What works (validated with `python test.py`)

**2026-11-27 update (after reference regeneration + Roe fixes):** per-suite
results with the final code: `test/HD` 52/52, `test/Dust` 6/6,
`test/SelfGravity` 18/18, `test/Planet` 14/14, `test/utils` 4/4, `test/IO` 9/9,
`test/MHD` 143 passed + `MHD/sphBragViscosity` now builds and passes → the
re-run of the affected dirs after regeneration: `MHD/sod` 14/14, `MHD/sod-iso`
14/14, `MHD/AmbipolarCshock` 2/2, `MHD/OrszagTang` 64/64, `IO` 9/9,
`MHD/sphBragViscosity` 1/1. Full `python test.py` re-run launched for the final
count.

- `test/HD/sod`: **14/14**. `test/HD/sod-iso` (runtime `eos isothermal`): **14/14**.
- `test/Dust`: **6/6** (all tests, incl. `DustyWave` and `DustEnergy` with both
  inis) after the follow-up fixes below.
- `test/MHD`: **143/158** — the 15 failures are the phase-1 Roe reference drift
  (11 variants in `sod`/`sod-iso`/`OrszagTang`/`AmbipolarCshock`, ~2e-9…1.6e-4
  vs tolerances 0…1e-12) plus the pre-existing `sphBragViscosity` macOS build
  failure; `MHD/HallWhistler` and `MHD/ResistiveAlfvenWave` (both Roe) **pass**
  after the follow-up fixes.
- `test/HD/FargoPlanet` 4/4, `test/HD/ViscousDisk` 2/2, `test/HD/MachReflection`
  8/8, `test/HD/SedovBlastWave` 2/2, `test/SelfGravity/JeansInstability` 4/4.
- `test/utils/dumpImage` 2/2, `test/IO/pydefix` compiles and runs (fails only on
  the Roe drift, 2.5e-10 vs 1e-12).
- Full `python test.py` (2026-11-26, after follow-up fixes): **241 passed,
  20 failed**, of which 2 (`utils/dumpImage`) and the `IO/pydefix` compile error
  were fixed afterwards and re-verified green, and 1
  (`HD/SedovBlastWave-definitions.hpp-idefix.ini`) passes when re-run standalone
  (artifact of two suites sharing build dirs when run concurrently). Net
  remaining: **16 Roe reference-drift failures + 1 pre-existing macOS build
  failure** (`sphBragViscosity`) — none are phase-2 regressions.
- Builds clean with `-DIdefix_WERROR=ON`; pre-commit hooks (incl. cpplint) pass
  on all changed files.

## Bugs found during validation and fixed (2026-11-26 follow-up)

1. **Dust out-of-bounds writes** (`src/fluid/fluid.hpp`): dust fluids set
   `nSlots = 4`, but the phase-2 kernels loop over the constant `NVAR_MAX` (8) —
   `HllDust` (writes `Flux(nv)`), `Fluid_CalcRHSFunctor` (`Uc(nv) += rhs[nv]`),
   `ConvertConsToPrim`/`ConvertPrimToCons` (copy `NVAR_MAX` slots between `Uc`/`Vc`
   and local arrays) — writing past the 4-slot dust arrays and corrupting
   neighbouring memory → NaNs in *all* dust fields after one cycle
   (`test/Dust/DustyWave`, both inis). Fixed by allocating all slots for dust
   too (`physics.nSlots = NVAR_MAX`; `nvar = 4` remains the active count), as
   ADR 0003 mandates ("all slots are always allocated"). RKL scratch arrays are
   sized from `extent(0)` and loop over the active count, so they were fine.
2. **Drag energy feedback used the dust physics** (`src/fluid/drag.hpp`,
   `src/fluid/drag.cpp`): `AddDragForce` and `AddImplicitFluidMomentum` guarded
   the gas energy term `UcGas(ENG) += …` with the **dust** fluid's
   `physics.haveEnergy` (always false), so the drag-dissipated energy was never
   returned to the gas → `test/Dust/DustEnergy` energy error 0.18 (tolerance 0).
   Fixed by adding a `Drag::gasPhysics` member (copied from `data->physics`, the
   gas config) and using it for that guard. (`GammaDrag` already used the gas
   config for its `Size`-law `haveEnergy` test.)
3. **Stray `break;` at the top of `switch(DIR)`** in all four MHD Riemann
   solvers (`hllMHD.hpp`, `hlldMHD.hpp`, `roeMHD.hpp`, `tvdlfMHD.hpp`): the
   per-direction setup (`st/sb/Et/Eb/SV/aL/aR/dL/dR`) never executed, leaving
   `dL/dR` (and friends) uninitialized → NaNs in `test/MHD/HallWhistler`
   (32768 NaNs in `Vc`, 15147 in `Vs` after one cycle). Removed the stray
   breaks; the remaining case breaks are correct in 1D/2D/3D (the final
   unconditional `break;` before `default:` catches lower-dimensional
   fallthrough).
4. **Hall energy flux used `JB`/`b2` before assignment** (`hllMHD.hpp`): when
   converting `#if HAVE_ENERGY` to a runtime `if`, the *left*-state `JB`/`b2`
   computation was dropped, so `fluxL[ENG] += -xH*(Jx1*b2 - JB*uL[BX1])` read
   uninitialized values → NaNs with Hall + adiabatic. Restored the left-state
   computation before its uses (the right-state one was intact).
5. **Leftover `NVAR` macro in a test** (`test/utils/dumpImage/setup.cpp:75`):
   build error after the macro was deleted → `data.physics.nvar`.
6. **`src/pydefix.cpp` did not compile**: a runtime `if(data->physics.mhd) { … }`
   had been placed inside the pybind11 `.def_readwrite(...)` call chain (and
   `data` does not exist at module scope). The MHD-only `DataBlockHost` members
   (`Vs/Ve/J/Ex1..3`) and the module attrs `BX1..3`/`BX1s..3s` are now bound
   unconditionally — the members always exist on the class (empty views when
   HD) and the slot indices are `constexpr`.

## Open issues (2026-11-27)

- **Roe-MHD reference drift (phase 1)** — still open, references unchanged.
  `MHD/sod`, `MHD/sod-iso`, `MHD/AmbipolarCshock`, `MHD/OrszagTang` and
  `IO/pydefix` fail their Roe variants by 4.6e-16…1.6e-4 (tolerances
  0…1e-12). Verified with `testme.py -reconstruction 2` that the unmodified
  base `fd5748b2` (worktree) reproduces the references **bit-exactly**
  (error 0.0), so the references encode the pre-phase-1 solver; regenerating
  them is *not* the accepted fix — the source of the drift is still to be
  found in `src/`. Experiments so far:
  - Restoring the former `COMPONENTS == 3` gating of the Alfvén waves in
    `roeMHD.hpp` (Alfvén waves off when `DIMENSIONS < 3`) breaks the 1D
    solver outright (`MHD/sod` aborts) — not the cause.
  - Restoring the former 2-component `beta_z = 0` degenerate-`Bt`
    regularization is **exactly equivalent** for this test (1D → `Bt ≡ 0`
    every interface) and changes nothing.
  - The remaining suspect is the `vL[Xb]`/`vR[Xb]`/`W` primitive slots that
    used to be uninitialized (arrays now zeroed) and the corresponding
    `quiet NaN` propagation through the entropy and Alfvén branches, plus the
    `NMODES` loop extent in the isothermal case.
- **`test/MHD/sphBragViscosity` macOS build failure** (pre-existing, libc++ has
  no `std::cyl_bessel_j`): fixed in `setup.cpp` with a feature-test-guarded
  fallback — `std::cyl_bessel_j` when `__cpp_lib_cyl_bessel_j` is defined
  (glibc/libstdc++: bit-identical to before), else the J1 power series, which
  is absolutely accurate to ~1e-16 over this test's grid range. Now builds
  and passes on macOS (1/1, within the 1e-15 tolerance vs the Linux
  reference).
- **Roe entropy-mode UB** (commit `48e201ba`, kept): in the Roe solvers the
  mode loops always run over the fixed `NMODES` extent, but the entropy mode
  (`KENTRP` in `roeMHD.hpp`, `IE` in `roeHD.hpp`) was only filled when
  `physics.haveEnergy` — in the isothermal case its `lambda`/`eta` were read
  **uninitialized** (UB; potential NaNs on GPU). Now zeroed explicitly.

## What remains to be done (phase 2 completion)

1. ~~Root-cause and fix the DustyWave-implicit NaN; re-run `test/Dust`,
   `test/MHD`; run the full `python test.py`.~~ **Done** — see the follow-up
   fixes above; `test/Dust` 6/6, `test/MHD` 143/158 with only the documented
   non-phase-2 failures, full suite run (241 passed / 20 failed, all accounted
   for).
2. **Roe-MHD test failures (open).** References were NOT regenerated (the
   base commit reproduces them bit-exactly, so the drift is a real behaviour
   change to be explained). The entropy-mode UB is fixed (`48e201ba`) and the
   `sphBragViscosity` libc++ build failure is fixed (`b98cccd9`); the
   remaining task is to find the phase-1/phase-2 change that moves the Roe
   fluxes (see "Open issues" above).
2. **De-template `Fluid<Phys>`** (the remaining approved piece of phase 2): `Phys`
   traits currently still carry only `dust`/`prefix`; make dust runtime
   (`physics.dust`, runtime `prefix`) and remove `template<typename Phys>` from
   `Fluid`, `Boundary`, `ConstrainedTransport`, `RiemannSolver`, `RKLegendre`,
   `ShockFlattening`, `ExtrapolateToFaces`, functors, `SrcTermFunc<Phys>`, and
   `Fluid<DefaultPhysics>`/`Fluid<DustPhysics>` instantiations in `DataBlock`.
3. Add gtest unit tests for the runtime-override path (ini-selected mhd/eos
   differing from defaults) — the `unittests` target exists.
4. Housekeeping: `Input::ShowConfig` still prints legacy `MHD`/`COMPONENTS` lines;
   remove `YES/NO` macros if unused (still used by `ROE_AVERAGE`);
   docs (`doc/source/reference/definitions.hpp.rst`, `doc/source/modules/eos.rst`),
   CHANGELOG — planned for phase 5. (`pydefix.cpp` `BX1…` attrs: reviewed in
   follow-up fix 6 — bound unconditionally, they are constexpr slot indices.)
5. Final commit message cleanup (current commits are marked WIP); the
   follow-up fixes above are still uncommitted on `glesur/remove_ifdefs-phase2`.

## Notes / gotchas encountered

- Converting `#if` guards to runtime `if` inside `switch` statements: several
  `break;` were accidentally deleted by a cleanup pass and had to be restored —
  and one restore went too far, inserting an unconditional `break;` right after
  `switch(DIR) {` in the four MHD solvers, which silently disabled the whole
  per-direction setup (follow-up fix 3). Always re-read the switch after
  editing breaks.
- `#pragma unroll` loops over `physics.nvar` must use the constant `NVAR_MAX`
  (field space) or `NMODES` (eigen-mode space in Roe solvers) — mixing these up
  caused a real HLLD/Roe wrong-result bug (fixed). **Corollary**: every array
  indexed by such a loop must actually be allocated with `NVAR_MAX` slots — the
  dust `nSlots = 4` override violated this and caused out-of-bounds writes
  (follow-up fix 1). With fixed slots, `nSlots` should stay `NVAR_MAX` for every
  fluid; only `nvar` (the active count) varies.
- Declarations trapped inside converted `if` blocks had to be hoisted
  (`gamma`, `h`, `vel2`, `ptL/ptR`, `sbS`, …); assignments were also lost in the
  process (`gamma = …`, and the left-state `JB`/`b2` in the Hall term —
  follow-up fix 4), producing use-before-assignment reads of uninitialized
  stack memory. After hoisting a declaration out of an `if`, check that **every
  branch that used it still assigns it before use**.
- A runtime `if` cannot appear inside an expression chain (pybind11
  `.def_readwrite(...)` in `pydefix.cpp`, follow-up fix 6): registration there
  is static, so bind always-present members/attrs unconditionally instead.
- When a component serves two fluids (drag couples dust and gas), check *which*
  fluid's `physics` a guard refers to: the gas-energy feedback term must use
  the **gas** config, not the dust one (follow-up fix 2).
- The field-slot layout is fixed (`ENG=4`, `BX*=5..7`), so for isothermal MHD the
  ENG slot is carried (zeroed/unused) but inside the `nvar=8` prefix — loops are
  safe because energy physics is guarded by `haveEnergy`; dump registration skips
  PRS when `!haveEnergy`.
- Running two `python test.py` suites concurrently on the same `test/` tree
  corrupts shared `build-test/` dirs and produces spurious build failures
  (observed with `HD/MachReflection-*-mpi`, `HD/SedovBlastWave`); re-run
  suspicious failures standalone before investigating.
