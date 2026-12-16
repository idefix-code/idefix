# Rebase onto develop (2026-12-12) — implementation notes

Branch: `glesur/remove_ifdefs-rebased` (was `ifdef_suppression_perfs_ok` /
`perf/phase4-kp-geometry` content at `d17f439a`, 29 commits over old base
`fd5748b2`). develop had moved to `c00857b0` (radiation merge #429, restart
bit-for-bit fix #422, gtest Column tests #426/#430, test.py #427).

## How the rebase was done

The 29 commits were replayed **per phase** (squashed) onto develop with
`git diff <prev-phase-tip> <phase-tip> | git apply --3way`, resolving conflicts
once per phase instead of once per commit (the same core files are touched by
every phase *and* by develop, so per-commit replay would conflict repeatedly):

1. `bb6d2374` Phase 1 (COMPONENTS=3) — from `25e640cb`,`3328b36f`
2. `698762e7` Phase 2 (runtime MHD/energy/EOS, fixed slots) — from `a3e05627..9ef37756`
3. `3c9d9825` Phase 2 perf (KernelPhysics hot kernels) — from `88306b4f`
4. `026925a2` Phase 3 (runtime ndim) — from `a4c9d0fc..afb3bba9`
5. `18abcdaf` Phase 4 (runtime geometry) — from `ab41b122..bfd4b44b`
6. `33f0cf03` Phase 4 perf (KP-templated EOS accessors, forEachGasPhysics) — from `c682c7b7..d17f439a`
7. `5589d1dd` test(Radiation) conversion to runtime config

## Radiation (#429) integration — the main new work

develop's radiation was built on `Fluid<Phys>` with `Phys::radiation` and a
`RadiationPhysics` trait. After the rebase:

- `Physics` POD gained `bool radiation`; trait structs keep only
  `dust`/`radiation`/`prefix`/`nvar` (compile-time per fluid kind).
- `DataBlock` keeps `haveRadiation` + `std::vector<std::unique_ptr<Fluid<RadiationPhysics>>>`,
  created in `InitPhysics` from `[Rad]`; `DataBlockHost` mirrors `RadVc/RadUc`.
- All `if constexpr(Phys::radiation)` hooks kept (trait still exists); the
  `Phys::mhd/pressure/...` ones were already runtime `physics.*`.
- `eos_adiabatic/isothermal.hpp` (deleted by phase 2, modified by #429) →
  `mu`/`GetMu()` ported into the tagged-POD `eos.hpp` (parsed from `[Hydro] mu`).
- `radsource.cpp`: `#ifndef ISOTHERMAL` guards → runtime
  `if(data->physics.eos == EosType::Adiabatic)`; `DefaultPhysics::nvar` →
  `NVAR_MAX` arrays + runtime `nvarGas`/`physicsGas` captured by value.
- Radiationsolvers: `Phys::nvar` → kept via `RadiationPhysics::nvar{4}`;
  `K_PrimToCons<Phys>` → `<Phys, KernelPhysics<false,false>>` with a dummy
  `EquationOfState{}` (EOS unused for radiation); `ExtrapolatePrimVar` →
  `<KernelPhysics<false,false>>` explicit tag.
- `K_ConsToPrim`/`K_PrimToCons` (KP-templated) keep a runtime-physics overload
  for the cold radsource path.
- Latent bug in develop fixed in passing: the cylindrical/polar radiation
  source-term lines ended with an extra `)` (never compiled before because
  `#if GEOMETRY` removed them in cartesian builds); with runtime geometry the
  branches are always parsed.
- gtest helpers: `UnitTestApp` takes a runtime `Geometry` (writes
  `[Grid] geometry` + matching X-grid ranges); `testColumn.cpp` builds a
  spherical app explicitly instead of `#if DIMENSIONS==3 && GEOMETRY==SPHERICAL`.
- New `test/Radiation/*` converted to runtime config: no macros in
  `definitions*.hpp`, lower-dim inis trimmed to active X-grids (runtime ndim),
  `geometry spherical` / `mhd yes` ini keys where needed, pulse's
  definition-file variants → 1D spherical + 3D Cartesian ini variants that keep
  the pre-existing reference names (spherical 2D/3D have no dimension-specific
  reference dumps and are not run), setup.cpp `GEOMETRY==`/`#if MHD` →
  `d.physics.geometry`/`d.physics.mhd`.

## Restart fix (#422) / gtest (#426, #430)

Merged cleanly: `DataBlock`/`DataBlockHost` ctors take `init_phys` with
`InitStorage`/`InitPhysics` split (ParsePhysics stays in the ctor);
`ncycles` dump registration, zero-padded dump strings, `xdmfFileNumber`,
HDF5 track-times off, `GetNCyclesThisRun()` all coexist with runtime physics.

## Validation after rebase

- Builds clean (0 errors): `test/HD/sod` (with `-DIdefix_GTEST=ON`),
  `test/MHD/OrszagTang`, `test/Radiation/shocks`.
- `unittests`: 29/29 pass (incl. Column tests on a runtime-spherical UnitTestApp).
- `python test.py -subdir test/HD/sod`: **14/14 passed**.
- `python test.py -subdir test/MHD/OrszagTang`: **64/64 passed**.
- `python test.py -subdir test/Radiation/shocks`: **10/10 passed** (HLL + HLLC rad
  solvers, sub/super-Eddington; needed the NVAR_MAX array fix below — the rad
  solver local arrays must be NVAR_MAX-sized because ExtrapolatePrimVar<KP>
  writes all slots, while physics loops stay at Phys::nvar).
- Full `python test.py` scan (system Python): every non-pulse failure was a
  `ModuleNotFoundError` for `scipy`/`pybind11` in the interpreter, not a code
  failure. Re-ran the affected categories under `test/env`: HD/sod **14/14**,
  IO/pydefix **2/2**, SelfGravity/JeansInstability **4/4**, and
  Radiation/pulse **12/12** after restoring the 1D-sph/3D-cart naming.
- Pulse's generic `definitions.hpp` and the 1D spherical inis are new files
  under the ignored `test/**/` tree; they must be force-added (`git add -f`).
