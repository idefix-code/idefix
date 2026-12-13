# Plan — replace compile-time physics macros with runtime configuration

Status: approved design (see `agent/adr/0003-runtime-physics-config.md`); this document is
the execution plan. Each phase ends with the **full `python test.py` suite green**.

Macros being removed from `src/`: `COMPONENTS`, `DIMENSIONS`, `GEOMETRY`,
`HAVE_ENERGY`, `MHD` (and the `ISOTHERMAL` define that derived `HAVE_ENERGY`), and
`ORDER` (phase 5, from CMake `-DIdefix_RECONSTRUCTION`; see ADR 0004).
~640 preprocessor guard sites in 63 `src/` files; code-generation macros
`EXPAND/SELECT` (185 sites), `D_EXPAND/D_SELECT` (129), `IOFFSET/JOFFSET/KOFFSET`
(141 lines), `AVERAGE_3D_*/4D_*` (3 files) in `src/macros.hpp`/`src/idefix.hpp`.

## Target architecture (end state)

- **`Physics` runtime object** (`src/physics.hpp`): a device-copyable POD parsed **once**
  in `main.cpp` right after `Input` (no new ini block). Fields (host+device):
  `Geometry geometry; int ndim; bool mhd; bool haveEnergy; EosType eos; bool dust;
  int nvar; int nActive...` — POD only: no `std::string` (the `Hydro`/`DustN` prefix
  stays a host-side concern). Owned by `DataBlock`, stored on `Grid` (`geometry`,
  `ndim`), **passed by value into every kernel** that needs it (same pattern as the
  EOS today: bitwise-copied into the Kokkos functor).
- **Field slots**: fixed `enum`/constexpr indices — `RHO=0, MX1=1, MX2=2, MX3=3,
  ENG=4, BX1=5, BX2=6, BX3=7` (replaces the `RHO/MX*/ENG/BX*` macros in `idefix.hpp`;
  `pydefix.cpp` exposes the enum values to Python instead of the macros). **All slots
  are always allocated** (`Vc/Uc/Flux` get extent 8 + tracers); the runtime `nvar` is
  the *active field count*: loops that mean "physical fields" use `nvar`; raw memory
  ops may use the full extent.
- **StateContainer / dump**: the active count is stored on the container (set at
  registration); `AddAndStore`/`CopyFrom`/`AllocateAs` loop `n < nActive` (today they
  loop `extent(0)`); dump registration (`fluid.hpp:598-707`) loops `i < nvar+nTracer`
  instead of `Phys::nvar+nTracer`. Restart stays name-based (`dump.cpp`), so fixed slot
  names keep old dumps readable; a config mismatch on restart is a warning today and
  stays one, with an explicit check added for `mhd`/`eos` changes.
- **EOS**: `EquationOfState` becomes a tagged POD (`Type{Adiabatic, Isothermal, Custom}`,
  `real gamma; real csiso; IdefixArray3D<real> isoSoundSpeedArray;` + host-only func
  pointer kept out of device use) with 4 `KOKKOS_INLINE_FUNCTION` methods
  (`GetGamma/GetWaveSpeed/GetInternalEnergy/GetPressure`) switching on the tag —
  no virtual dispatch (it is called inside device kernels). Custom `EOS_FILE` stays
  compile-time behind `Type::Custom` delegating to user inline functions.
- **`Fluid<Phys>` de-templated**: one `Fluid` class; `dust` is a runtime flag in
  `Physics`. All `if constexpr(Phys::mhd/pressure/dust/eos)` (62+ sites) become
  runtime `if(physics.xxx)` with `physics` captured by value.
- **`ndim`**: derived in the `Grid` constructor from `X?-grid` presence
  (`ndim = 1 + max{dir : CheckEntry("Grid","X<dir+1>-grid") > 0}`; `X3` without `X2` →
  error). Absent dirs already get `np_int=1, nghost=0`, extent-1 views. All
  `if(dir<DIMENSIONS)` → `if(dir<ndim)`; `for(dir<DIMENSIONS)` → `for(dir<ndim)`;
  `std::array<...,DIMENSIONS> FluxRiemann` → `std::array<...,3>`; the two
  `if constexpr(dir+1<DIMENSIONS)` recursions (`evolveStage.hpp:41`, `rkl.hpp:699`)
  → plain runtime loops; xdmf VLAs → fixed 3; `-dec` argv parsing (`input.cpp:142`)
  consumes numeric tokens generically, count checked against `ndim` in `Grid`;
  compile-time `#error`s (cylindrical+3D, `-dec` count) → runtime `IDEFIX_ERROR`.
- **Geometry**: `enum class Geometry {Cartesian, Cylindrical, Polar, Spherical}` on
  `Grid`/`DataBlock`, set from `[Grid] geometry`. Branch-heavy code is split into
  **one function per geometry** dispatched once per launch by `switch(geometry)`
  (candidates: `makeGeometry.cpp`, curvature source terms in `addSourceTerms.hpp` /
  `calcRightHandSide.hpp`, `viscosity.cpp`, `bragViscosity.hpp`/`bragThermalDiffusion.hpp`,
  `calcCurrent.hpp`, `fargo.*`, `laplacian.cpp`, CT/EMF files, `axis.*`); ≤2-branch
  cases stay inline runtime `if`. Inheritance only if a class gets unreadable.
- **Code-generation macros**: `AVERAGE_3D_*/4D_*` → clamp-based `KOKKOS_INLINE_FUNCTION`
  helpers (`max(j-1,0)` etc. — verified numerically identical at all current call sites);
  `IOFFSET/JOFFSET/KOFFSET` → runtime offsets (`IOFFSET=1` always, `JOFFSET=(ndim≥2)`,
  `KOFFSET=(ndim==3)`); `D_EXPAND` → runtime `for(dir<ndim)` loops where
  direction-parametric, else three explicit statements guarded by `if(dir<ndim)`;
  `EXPAND/SELECT` → unconditionally 3-arg (phase 1), cosmetic write-out later.

## Input-file reference (new/changed keys)

| Key | Block | Values | Replaces |
|---|---|---|---|
| `geometry` | `[Grid]` | `cartesian\|cylindrical\|polar\|spherical` | `GEOMETRY` in definitions.hpp |
| (implicit) | `[Grid]` | `X2-grid`/`X3-grid` presence ⇒ `ndim` | `DIMENSIONS` |
| `mhd` | `[Hydro]` | `yes\|no` | `-DIdefix_MHD` + per-problem CMakeLists |
| `eos` | `[Hydro]` | `adiabatic\|isothermal` (`gamma` / `csiso` entries unchanged) | `ISOTHERMAL` / `HAVE_ENERGY` |
| `reconstruction` | `[Grid]` | `constant\|plm\|limo3\|ppm` (default `plm`; `ppm` ⇒ 3 ghost cells) | `ORDER` / `-DIdefix_RECONSTRUCTION` |
| `highOrder` | `[Fargo]` | `yes\|no` (default: the `-DIdefix_HIGH_ORDER_FARGO` build value) | `HIGH_ORDER_FARGO` derived from `ORDER>=3` |

## Phases

### Phase 1 — `COMPONENTS=3` (mechanical) — DONE (2026-11)
- `src/macros.hpp`: `EXPAND(a,b,c)`/`SELECT(a,b,c)` defined unconditionally (3-arg).
- Deleted all `#if COMPONENTS…` guards in `src/` (19 files), keeping the `==3` branch;
  `idefix.hpp`: field macros use literal 3, geometry alias blocks (`iVR/iVZ/…`)
  unconditional.
- **Numerical subtlety found and fixed**: in `roeMHD.hpp`, the degenerate-`Bt`
  branch (`Btmag < 1e-9`) used to set `beta_z = beta_y = 1.0` only for
  `COMPONENTS == 3`. With `COMPONENTS=3` fixed, 1D/2D problems (where `Bz ≡ 0`) picked
  up spurious Alfvén-wave coupling and drifted ~4e-8 from the 2-component reference
  dumps. Fix: `beta_z = 1.0` only when `DIMENSIONS == 3`, else `0.0` (reproduces the
  old lower-dimensional references to 1e-14; 3D behaviour unchanged). The
  `SELECT` sites there were replaced by plain code. In phase 3 this becomes a
  runtime `ndim == 3` test.
- Tests: removed `COMPONENTS` from all 63 `definitions*.hpp`; deleted `#if COMPONENTS`
  guards in AmbipolarCshock(3D)/ResistiveAlfvenWave setup.cpp (keeping the `==3`
  branch); `noDivBragViscosity.cpp:97` `COMPONENTS` → `3`. `EXPAND` call sites in
  tests unchanged (fixed 3-arg macro).
- Validate: `test/HD/sod`, `test/MHD/OrszagTang`, `test/SelfGravity/JeansInstability`
  pass; full `test/HD` + `test/MHD` suites running. cpplint clean on changed files.
  Note: `test/MHD/sphBragViscosity` does not compile on macOS/libc++ at HEAD either
  (`std::cyl_bessel_j` missing) — pre-existing platform issue, unrelated.

### Phase 2 — runtime `MHD` / `HAVE_ENERGY` / EOS, fixed slots + active count, de-template `Fluid`
- `physics.hpp`: `Physics` POD with runtime `mhd`, `eos`/`haveEnergy`, `nvar`, `dust`;
  parsed once in `main.cpp`; threaded into `Grid`/`DataBlock`; `Fluid<Phys>` → `Fluid`.
- `idefix.hpp`: field-index macros → fixed slot enum; `NFLX/NVAR` macros removed
  (`nvar` is runtime). Allocate `Vc/Uc/Flux` with **all** slots (8 + nTracer).
- Replace 34 `MHD` + 62 `HAVE_ENERGY` guards and all `if constexpr(Phys::*)` with runtime
  `if(physics.…)` (config captured by value in kernels). CT/EMF, `Vs`/`Ve` allocation,
  dump of `J`/`Vs`, pydefix bindings, divB logging → runtime-guarded.
- EOS tagged POD (above); `[Hydro] eos = adiabatic|isothermal`; `[Hydro] mhd = yes|no`.
- `StateContainer`: store active count; `AddAndStore/CopyFrom/AllocateAs` loop
  `n < nActive`; dump registration loops `i < nvar + nTracer`.
- Tests: add `mhd = yes` to every MHD test ini (30 dirs), `eos = isothermal` to the 28
  `ISOTHERMAL` dirs; delete `enable_idefix_property(Idefix_MHD)` from the 30
  per-problem `CMakeLists.txt`; remove `ISOTHERMAL` from definitions.hpp; convert the
  17 `HAVE_ENERGY` guard sites in 10 test files to runtime `if (d.physics.haveEnergy)`
  (device lambdas capture the config by value).
- Validate: full `python test.py` + new gtest unit tests for the override path
  (ini-selected mhd/eos differing from any default).

### Phase 3 — runtime `ndim` (`DIMENSIONS`) — DONE (commits `68801076`, `89f838c1`)
- `Grid` derives `ndim` from `X?-grid` presence; `Physics::ndim` carries it to kernels.
- `macros.hpp`: `D_EXPAND`/`D_SELECT`/`IOFFSET*` deleted; `dirOffset(dir,ndim)` and
  clamp-based `AVERAGE_3D/4D_*` inline functions replace them.
- `FluxRiemann` → `std::array<…,3>`; `LoopDir` recursions capped with
  `if constexpr(dir+1<3)` + runtime check; xdmf VLAs → 3; `-dec` parsing generic.
- Tests: `DIMENSIONS` removed from all `definitions*.hpp`; 20 lower-dim inis had dummy
  1-cell `X2/X3-grid` lines removed; test sources use `physics.ndim`.
- Implementation notes: `agent/implementation/phase-3-runtime-ndim.md` (gitignored).
- Validate: full `python test.py` (see run log).

### Phase 4 — runtime `geometry` (`GEOMETRY`) — DONE (commit `34a40eb5`)
- `enum class Geometry` parsed from `[Grid] geometry` in `Grid` ctor; stored on
  `Grid`/`DataBlock` (`Physics::geometry`); dump/xdmf/vtk geometry attributes read from it.
- Branch-heavy code: converted to runtime `if(geometry == ...)` on the by-value
  `geometry` instead of per-geometry function splitting (accepted by ADR consequences;
  no FP reassociation, so references stay valid) — 247 guard sites in 31 files;
  `FargoFlux` gained a `Geometry` parameter; class-scope members (sinx2/rt/...) made
  unconditional and always allocated.
- Cylindrical+3D `#error` → runtime check; `gridHost.cpp` absent-dir defaults become
  geometry-dispatched. ✅
- Tests: remove `GEOMETRY` from definitions.hpp ✅ (63 files, plus `#error` guard in
  `idefix.hpp`); add `[Grid] geometry` to non-Cartesian test inis ✅ (34 inis);
  SedovBlastWave's `definitions-spherical.hpp` build-variant became an **ini variant**
  ✅ (`idefix-spherical.ini`, testme.json namings now `ini`); converted the `GEOMETRY`
  guard sites in test sources (SedovBlastWave, sphBragViscosity) to runtime checks ✅.
  Restart dumps with a different geometry now fail with an explicit error ✅.
- Validate: full `python test.py` (see run log).
- Implementation notes: `agent/implementation/phase-4-runtime-geometry.md` (gitignored).

### Phase 5 — runtime `reconstruction` (`ORDER`) — DONE (2026-12-13)
- Full design and file-by-file plan: `agent/adr/0004-runtime-order.md`.
- Implementation notes: `agent/implementation/phase5-runtime-order.md`.
- `enum class Reconstruction : int {Constant=1, PLM=2, LimO3=3, PPM=4}` in `idefix.hpp`
  (integer values = legacy `ORDER`); `#error` if a `definitions.hpp` still defines `ORDER`.
- `[Grid] reconstruction = constant|plm|limo3|ppm` (default `plm`) parsed and validated in
  `Grid::Grid(Input&)`; `nghost = 3` only for `ppm`; copied into `Physics::reconstruction`
  by `DataBlock`. `#if ORDER<1||ORDER>4` check, `showConfig.hpp` and `radsource.hpp`
  guards become runtime.
- Tag dispatch: `forEachReconstruction()` in `physics.hpp`, used **only** in
  `RiemannSolver::CalcFlux` (nested inside `forEachGasPhysics`; `KernelPhysics` unchanged).
  The order moves from the `ExtrapolateToFaces` class parameters to
  `ExtrapolatePrimVar<REC,KP>`; solvers become `<DIR,KP,REC>` (dust/rad `<DIR,REC>`);
  `CalcRiemannAverage<REC>` keeps two useful instantiations (PPM vs McLim) dispatched in
  `CalcCornerEMF`.
- Fargo decoupled from the scheme: `[Fargo] highOrder = yes|no` (default = the
  `-DIdefix_HIGH_ORDER_FARGO` build value), `FargoFluxPLM`/`FargoFluxPPM` + runtime branch.
- Dump: `reconstruction` integer field (initialised to the current value); a restart at a
  different order warns and continues.
- Build: `Idefix_RECONSTRUCTION`, its `add_compile_definitions("ORDER=…")` block and
  `test/MHD/MTI`'s `set_idefix_property` removed.
- Tests: order moves into the ini. 6 dirs sweep it (`HD/sod`, `HD/sod-iso`, `MHD/sod`,
  `MHD/sod-iso`, `MHD/LinearWaveTest`, `MHD/OrszagTang`): +48 `<stem>-limo3|-ppm.ini` files,
  `reconstruction = plm` in their base inis, `limo3` in `MHD/MTI`'s three inis, and **48
  reference dumps renamed** (`git mv`, uncommitted in the `reference/` submodule — no new
  dumps). The `reconstruction` variant key is removed from all 49 `testme.json`, from the
  schema, from `pytools` (`-reconstruction` CLI, CMake mapping) and from the fixture unit
  tests; `idfxTest.reconstruction` becomes ini-derived via `inifix` (no more log-string
  matching) and still drives reference naming. The 6 `testme.py` get explicit ini lists.
- Validate: bit-identical dumps for sod/OrszagTang at `plm|limo3|ppm`; unknown-value error;
  restart-at-different-order warning; ghost counts 2/3; compile-time delta recorded; then
  full `python test.py` + `--validate-testme-jsons` + `pytest pytools/tests`.

### Phase 6 — build & docs cleanup
- Top-level `CMakeLists.txt`: remove `option(Idefix_MHD)` and the
  `add_compile_definitions("MHD=…")`; `YES/NO` fallback in `idefix.hpp` removed.
- `definitions.hpp` mechanism kept for user defines, but no longer carries the removed
  macros; update `doc/source/reference/definitions.hpp.rst`, `doc/source/modules/eos.rst`,
  CHANGELOG.
- Validate: full `python test.py` + `python test.py --validate-testme-jsons`.

## Cross-cutting concerns

- **Kernel access**: every kernel that branches on a property takes the `Physics` POD by
  value (captured by `[=]`), never a global. User setup code reaches it via
  `DataBlock` (e.g. `d.physics.mhd`), including inside `KOKKOS_LAMBDA`s.
- **Restart/dump**: name-based matching is unchanged; field names are stable because
  slots are fixed. Add an explicit runtime error if a restart dump's recorded
  geometry/mhd/eos/ndim differ from the current run's config; a differing reconstruction
  order only warns (phase 5, ADR 0004).
- **MPI**: `-dec` token count validated against runtime `ndim`; `MPI_Cart_create` stays
  3-D with `nproc=1` in inactive dirs.
- **Performance**: runtime branches accepted (Q8); measure hot spots (Riemann solvers,
  CT) with `-profile` before/after each phase; template dispatch reserved for proven
  regressions.
- **Validation per phase**: full `python test.py` (legacy build per test dir, options now
  from ini) + gtest `unittests` for runtime-override paths + scratch runs. No test-tree
  reorganisation; `testme.json` schema untouched.

## Risks / open items

- De-templating `Fluid<Phys>` is the largest single diff (phase 2); enroll signatures
  (`SrcTermFunc<Phys>` etc.) lose their `Phys` parameter.
- `EVOLVE_VECTOR_POTENTIAL` stays compile-time (out of scope).
- Phase 5 instantiates the flux kernels once per reconstruction (≈96 → ≈400) and the EMF
  kernel twice; compile time must be measured and recorded. Tracer advection (always PLM) and
  the Braginskii flux limiters stay hard-wired to their own scheme — deliberately out of
  scope (ADR 0004), at the cost of them ignoring `[Grid] reconstruction`.
- `constant` (order 1) still has no reference dump; it becomes reachable from any ini but
  stays untested.
- sphBragViscosity test is the heaviest consumer of all macro families (59 EXPAND/D_EXPAND
  + 20 GEOMETRY + 9 DIMENSIONS sites) — treat it as the canary for phases 1/3/4.
