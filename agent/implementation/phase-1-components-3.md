# Phase 1 — `COMPONENTS=3` (fixed) — implementation notes

Date: 2026-11. Design: `agent/adr/0003-runtime-physics-config.md`, plan:
`agent/plans/runtime-physics-config.md`.

## What was done

`COMPONENTS` is no longer a macro anywhere. The number of vector components
(velocity, magnetic field) is fixed to 3.

### `src/` (19 files touched)

- `src/macros.hpp`: `EXPAND(a,b,c)` is now unconditionally `a b c` and
  `SELECT(a,b,c)` unconditionally `c` (the three `#if COMPONENTS == 1/2/3` blocks
  are gone). All 185 `EXPAND`/`SELECT` call sites compile unchanged.
- `src/idefix.hpp`: field-index macros use literal 3 — `MX2=2`, `MX3=3`, `ENG=4`,
  `BX1 = 4 + HAVE_ENERGY`, `BX2 = BX1+1`, `BX3 = BX1+2`, `NFLX = 1+2*3+HAVE_ENERGY`
  (MHD) / `1+3+HAVE_ENERGY` (HD), `TRD = NFLX-3`. The geometry alias blocks
  (`iVR/iVZ/iVPHI/…` for CYLINDRICAL/POLAR/SPHERICAL) are now unconditional.
- All `#if COMPONENTS …` guards deleted, keeping the always-true (`==3` / `>=2` /
  `>1`) branch: `calcCurrent.hpp`, `calcRightHandSide.hpp`, `addNonIdealMHDFlux.hpp`,
  `addSourceTerms.hpp`, `viscosity.cpp`, `calcNonidealEMF.hpp`, `hllMHD.hpp`,
  `roeMHD.hpp`, `roeHD.hpp`, `storeFlux.hpp`, `rkl/rkl.hpp`. Compound guards reduced
  to their `DIMENSIONS`/`GEOMETRY` part (e.g. `#if DIMENSIONS == 1 && COMPONENTS > 1`
  → `#if DIMENSIONS == 1`; `#if (GEOMETRY == POLAR && COMPONENTS >= 2) || …` →
  `#if GEOMETRY == POLAR || GEOMETRY == CYLINDRICAL`; `#elif COMPONENTS >= 2` in an
  `#if DIMENSIONS …` chain → `#else`).
- Value uses of `COMPONENTS` replaced by `3`: loop bounds (`drag.cpp` `MX1+3`,
  `hllMHD.hpp` `BX1+3`, `calcRightHandSide.hpp` `nv < 3`, `rkl/rkl.hpp`
  `nv-VX1 < 3`) and array extents (`viscosity.cpp`, `bragViscosity.cpp`,
  `gravity.cpp`).
- `src/physics.hpp`: `nvar` computed with literal 3 (`1+2*3+(pressure?1:0)` etc.).
- `src/input.cpp`: config printout now says `COMPONENTS=3 (fixed)`.

### Numerical subtlety found and settled

`roeMHD.hpp`: when the tangential field vanishes (`Btmag < 1e-9`), the unit vector
`beta` is undefined; the `COMPONENTS == 3` arm sets `beta_y = beta_z = 1.0`. With
`COMPONENTS=3` fixed, the `SELECT` sites were replaced by plain code
(`beta_y = By/Btmag; beta_z = Bz/Btmag`, degenerate: `beta_y = beta_z = 1.0`) —
i.e. **pure 3-component semantics everywhere**. Consequence: former
`COMPONENTS<3` problems (e.g. 1D/2D Roe-MHD) now use the full 3-component
degenerate-`Bt` regularization and drift at roundoff level (~1e-13, amplified to
~1e-4 across shocks) from their old reference dumps; the third component itself
stays exactly 0. A `DIMENSIONS`-gated `beta_z` was tried and **rejected**: it makes
2D match old 2-component references but breaks genuine 3-component 1D tests
(`MHD/ResistiveAlfvenWave`). Since `DIMENSIONS` becomes runtime in phase 3,
3-component semantics is the only consistent choice; affected references must be
regenerated (see Validation).

### `test/` (63 `definitions*.hpp` + 4 source files)

- Removed the `#define COMPONENTS …` line from all 63 `definitions*.hpp`.
- `MHD/AmbipolarCshock/setup.cpp`, `MHD/AmbipolarCshock3D/setup.cpp`: deleted the
  `#if COMPONENTS == 3` / `#endif` pairs around the `VX3`/`BX3` boundary copies.
- `MHD/ResistiveAlfvenWave/setup.cpp`: deleted the `#if COMPONENTS >= 2` /
  `#if COMPONENTS == 3` nest.
- `MHD/sphBragViscosity/noDivBragViscosity.cpp:97`: `COMPONENTS` → `3`.
- `EXPAND`/`D_EXPAND` call sites in test sources (69 sites in 7 files) needed no
  change thanks to the fixed 3-arg macro.

## Validation

- Builds clean with `-DIdefix_WERROR=ON` (the test runner sets it): HD/sod (1D,
  was COMPONENTS=1), MHD/OrszagTang (2D, was COMPONENTS=2), HD/ViscousDisk
  (2D spherical), MHD/OrszagTang3D.
- `python test.py -subdir test/HD/sod`: 14/14 passed.
- `python test.py -subdir test/MHD/OrszagTang`: 64/64 passed with the (rejected)
  beta_z gate; with pure 3-component semantics its 5 Roe variants differ ~4e-8
  from the old 2-component references (tolerance 1e-12) — see above.
- `python test.py -subdir test/SelfGravity/JeansInstability`: 4/4 passed.
- Full suites (this machine): `test/HD` **52/52 passed**; `test/MHD` **146 passed,
  12 failed**: `MHD/sod` (4), `MHD/sod-iso` (3), `MHD/AmbipolarCshock` (2),
  `MHD/ResistiveAlfvenWave` (2) — all former `COMPONENTS=2`, 1D, Roe, tolerance
  0/1e-14, failing at 1e-16…1e-4 (roundoff amplified by the shock); and
  `MHD/sphBragViscosity` (build failure, pre-existing on macOS, see below).
  All four non-sphBrag tests **pass at the pristine base `fd5748b2` on this
  machine** (verified in a git worktree), so the failures are caused by the
  COMPONENTS=3 semantics change, not the platform. Their reference dumps (in the
  external `idefix-code/reference` repo) encode the 2-component solver and need
  regeneration.
- cpplint clean on all changed `src/` files; `pre-commit run --all-files` all hooks
  pass.

## Known pre-existing issue (not caused by this phase)

`test/MHD/sphBragViscosity` does not compile on macOS/libc++ even at HEAD:
`setup.cpp:80` uses `std::cyl_bessel_j`, which libc++ does not provide. Unrelated
to phase 1.

## Not done yet (later phases)

- `doc/source/reference/definitions.hpp.rst` still documents `COMPONENTS`
  (phase 5, docs cleanup).
- `EXPAND`/`SELECT` still exist as macros; the cosmetic pass that writes the three
  statements out at each call site is optional future cleanup.
