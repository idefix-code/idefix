# Phase 4 — runtime `geometry` (removing the `GEOMETRY` macro) — progress report

Date: 2026-11-29. Design: `agent/adr/0003-runtime-physics-config.md`, plan:
`agent/plans/runtime-physics-config.md`. Branch: `glesur/remove_ifdefs-phase2`.

## What was implemented

- **`enum class Geometry : int {Cartesian=1, Cylindrical=2, Polar=3, Spherical=4}`** in
  `src/idefix.hpp` (integer values identical to the old `GEOMETRY` macro so that the
  `geometry` integer stored in dumps and VTK files keeps the same encoding).
  `src/idefix.hpp` now `#error`s if a `definitions.hpp` still defines `GEOMETRY`.
- **`Physics::geometry`** (POD field, device-copyable) + **`Grid::geometry`** member,
  parsed once in `Grid::Grid(Input&)` from `[Grid] geometry = cartesian|cylindrical|polar|spherical`
  (default `cartesian`, echoed by `GetOrSet`). `DataBlock` copies `grid.geometry` into
  `physics.geometry` next to `ndim`. The `Grid(SubGrid*)` constructor inherits it.
  The old compile-time `CYLINDRICAL + 3D` `#error` is now a runtime `IDEFIX_ERROR`;
  `isRegularCartesian` is set at runtime; `Grid::ShowConfig` prints the geometry.
- **Component aliases** `iVR/iMR/iBR/...` are no longer macros: they are
  `KOKKOS_INLINE_FUNCTION int iXX(Geometry)` helpers in `idefix.hpp` (radial is always
  X1; `iVZ` = X2 only in cylindrical; `iVPHI` = X2 only in polar; `iVTH` = X2).
  Call sites use `iVPHI(geometry)` with `geometry` captured by value in kernels.
- **~247 `#if GEOMETRY` guard sites in 31 src files** converted to runtime
  `if/else if` on `geometry` (mechanical script + manual fixes). Class-scope member
  guards (sinx2/tanx2/rt, dx1..3 vs Ax1..3/dV in shockFlattening, fargo scratch) were
  made unconditional members assigned unconditionally — the corresponding
  `DataBlock` arrays (`rt`, `sinx2`, ...) are now **always allocated** (cheap 1D
  arrays), so kernels can reference them in any geometry.
- **Scope gotchas** (same class as phase 3): declarations trapped in converted
  branches were hoisted (`meanDir`, `dirShift`, `Vadv`, `ek`, `r`, `sinth`,
  `vx1i/vx2i/vx3i`, `tan_1/s_1`, `biC/bbgradVC/...` in bragViscosity, `x0/y0/z0` and
  `r` in SedovBlastWave setup). `constexpr int Vadv` inside a runtime `if` became a
  plain `const int`.
- **`FargoFlux`** (free device function, both `HIGH_ORDER_FARGO` variants) gained a
  `Geometry geometry` parameter; all call sites pass it.
- **Outputs**: `Dump::geometry` is set from `data->physics.geometry` in `Init` before
  registration; `Dump::Read` now fails with an explicit error if the restart dump's
  recorded geometry differs from the current run's. `Vtk` gets runtime `geometry`
  (VTK flag via `VTKGeometryFlags` keyed on the enum) and a runtime `format`
  member: `VTK_FORMAT` macro is gone — `RECTILINEAR_GRID` for cartesian/cylindrical,
  `STRUCTURED_GRID` for polar/spherical, branched at runtime in the ctor and
  `WriteHeader`. `Xdmf` writes the `geometry` HDF5 attribute from
  `data->mygrid->geometry` and converts node coordinates at runtime.
- **gridHost.cpp**: absent-direction default ranges (`xstart/xend`) and the
  axis-compatibility check are runtime-dispatched on `grid->geometry`.

## Tests

- `GEOMETRY` removed from all 63 `test/**/definitions*.hpp` (the `#error` guard in
  `idefix.hpp` would catch any leftover).
- `geometry = polar|spherical` added to the `[Grid]` section of all 34 inis in the
  26 non-cartesian test dirs.
- `HD/SedovBlastWave`: the `definitions-spherical.hpp` build variant became an **ini
  variant** (`geometry = spherical` in `idefix-spherical.ini`); `testme.json` namings
  changed to `ini`, both variants now use `definitions.hpp`; `definitions-spherical.hpp`
  deleted; `testme.py` reuses the same binary for the spherical run. The
  `python/1Dsolution` reference ini got `geometry = spherical`.
- `HD/SedovBlastWave/setup.cpp` and `MHD/sphBragViscosity/noDivBragViscosity.cpp`
  converted to runtime `if(data.physics.geometry == ...)`.

## Deviation from the plan

The plan suggested splitting branch-heavy functions into one variant per geometry
dispatched once per launch. In practice every guard converted cleanly to a runtime
`if` on the by-value `geometry` (the ADR's "Consequences" explicitly accept runtime
branches inside kernels), so no function splitting was needed; this keeps the diff
reviewable and bit-identical in FP association (no expression was reordered — a
phase-3 lesson). Per-geometry splitting remains available for profiling hotspots.

## Validation status (2026-11-29)

- All `src/*.cpp` pass a syntax-only compile (serial + MPI + HDF5 flags).
- cpplint + pre-commit hooks clean on all changed files.
- Targeted runs: `HD/sod` 14/14, `MHD/OrszagTang` 64/64, `HD/SedovBlastWave` 2/2
  (cartesian **and** spherical ini variants against their references),
  `HD/ViscousDisk` 2/2, `MHD/AxisFluxTube` 9/9, `HD/FargoPlanet` 4/4,
  `MHD/FargoMHDSpherical` 4/4, `Planet/PlanetSpiral2D` 2/2,
  `SelfGravity/UniformCollapse` 1/1, `IO/dump` 6/6 (incl. restarts), `IO/xdmf` 1/1.
- Smoke tests: 2D cylindrical scratch run completes; cylindrical+3D and an unknown
  `geometry` string fail with explicit runtime errors; restarting a cylindrical dump
  with `geometry = cartesian` fails with the explicit geometry-mismatch error.
- **Full `python test.py`: 261 passed, 0 failed** (`/tmp/full-phase4.log`, 57 min).

## Known remaining issues (not phase-4 regressions)

- `test/MHD/sphBragViscosity` macOS/libc++ build failure (`std::cyl_bessel_j`) — pre-existing.
- Phase 5 still pending: drop `-DIdefix_MHD` from CMake, docs (`definitions.hpp.rst`),
  CHANGELOG.
