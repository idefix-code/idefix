# Phase 3 — runtime `ndim` (removing the `DIMENSIONS` macro) — progress report

Date: 2026-11-28. Design: `agent/adr/0003-runtime-physics-config.md`, plan:
`agent/plans/runtime-physics-config.md`. Branch: `glesur/remove_ifdefs-phase2`.
Commits (all WIP-phase-3):
- `68801076` Phase 3 (WIP): runtime ndim replaces the DIMENSIONS macro (the bulk)
- `89f838c1` fix brace balance in calcRightHandSide fargo block (broke ORDER<4 builds)
- `5d67779e` Laplacian ctor uninitialized `data` pointer; xdmf MPI-view guard; AmbipolarCshock3D lambda
- `2e1e9297` ndim-before-physics-assignment in RKL/CT ctors; hoist haveAxis in ComputeMagFieldFromA
- `77410d4b` restore viscosity term dropped by a formatting split (tan_1 term, spherical divV)
- `3272492d` storeFlux Eb gating (ndim==3 not >1); legacy st/sb semantics in MHD solvers

## What was implemented

- **`ndim` is derived, not declared**: `Grid::Grid(Input&)` computes
  `ndim = 1 + (X2-grid present) + (X3-grid present)` via `CheckEntry("Grid","X?-grid") > 0`
  (error if `X3-grid` without `X2-grid`; cylindrical+3D → runtime error).
  `Grid::ndim` member; `DataBlock` copies it into `Physics::ndim` (`physics.ndim = grid.ndim`),
  so kernels/functors with a `Physics physics` member or `const Physics &physics` local use
  `physics.ndim` captured by value.
- **`-dec`**: `Input::ParseCommandLine` consumes all consecutive non-`-` tokens after `-dec`;
  the count check moved to the Grid ctor (`!= ndim`). `PrintOptions`/`ShowConfig` derive ndim.
- **`macros.hpp`**: `D_EXPAND`/`D_SELECT`/`IOFFSET`/`JOFFSET`/`KOFFSET` deleted.
  `dirOffset(dir, ndim)` = `(dir<ndim)?1:0`. `AVERAGE_3D_*`/`AVERAGE_4D_*` are now
  `KOKKOS_INLINE_FUNCTION` templates with clamped indices — exactly equal to the old
  per-dimension macros because inactive dims have extent 1.
- **Structural**: `FluxRiemann` → `std::array<…,3>` used to `ndim`; `Vs`/`Ve`/RKL scratch
  first extent = `physics.ndim`; the two `if constexpr(dir+1<DIMENSIONS)` LoopDir recursions
  became `if constexpr(dir+1<3) { if(dir+1<ndim) … }` (constexpr cap required — a bare
  runtime `if` still instantiates the recursion to infinite depth); xdmf VLAs → fixed `[3]`
  with runtime `rank`; `#error`s → runtime `IDEFIX_ERROR`.
- **~46 src files converted**: guards → runtime `if`, `D_EXPAND` sums → `v=a; if(ndim>=2) v+=b;
  if(ndim==3) v+=c;` (order-preserving), offsets → `dirOffset`.
- **Tests**: `DIMENSIONS` removed from all 57 readable `test/**/definitions*.hpp`;
  20 lower-dim inis had dummy 1-cell `X2/X3-grid` lines removed (presence-based ndim would
  otherwise promote them); test setup files use `physics.ndim`.

## Bugs found by the test suite and fixed

1. Brace imbalance in the calcRightHandSide fargo block → ORDER<4 builds broken (fixed `89f838c1`).
2. `const int ndim = ...` inserted *before* `physics = hydroin->physics` in RKL and
   ConstrainedTransport ctors → read default ndim=3 (wrong array extents, segfaults);
   Laplacian ctor read `data` member before `this->data = datain` → segfault under MPI.
   Lesson: patcher must insert after member assignment.
3. xdmf.cpp MPI-view block: `#elif`/`#endif` leftovers → `#endif without #if` in HDF5 builds.
4. `K_StoreEMF`/`K_StoreHLL` in storeFlux.hpp: `Eb` gated on `ndim>1` instead of `ndim==3`
   → null-deref segfault in 2D (emf->ey* not allocated below 3D). MTI crashed here.
5. MHD solvers `case(JDIR)`: `sb=-1` now set unconditionally; legacy macro left sb=+1
   below 3D → restored `if(ndim==3) sb=-1`.
6. A formatting script split a multi-line expression and dropped the
   `+Vc(VX2,k,j,i)/x1(i)*tan_1` term in spherical viscosity divV → ViscousDisk drift
   6.8e-11; fixed `77410d4b`, now bit-identical per-cycle.
7. corner-EMF sum was regrouped through a ternary (FP association change) → denormal-level
   drift in MHD Coarsening at tolerance 0; restored exact left-assoc order (`f016b0cb`),
   bit-identical after fix. Fargo `+= D_EXPAND` sites got the same treatment (temp var).
 8. `954b33a4`/`50770a7f` changed the Roe-MHD tangential-direction normalisation for
    `ndim<3`: the degenerate-branch test switched from `BtmagRaw > 1e-9` to
    `Btmag > 1e-9` and `beta_z` became 0 instead of 1 in the `Bt -> 0` branch. In 1D MHD
    tests with a decaying wave (ResistiveAlfvenWave) the tangential field crosses the
    1e-9 threshold, so the two round-off-different magnitudes flip the branch for
    different cells and beta_y jumps between sign(By) and 1.0, giving a 2.9e-9 drift
    vs the reference (tolerance 1e-14). Fixed by keeping the `ndim==3` path of
    `50770a7f` (Btmag threshold, By/Btmag) and restoring the exact `3272492d`
    semantics for `ndim<3` (BtmagRaw threshold, By/BtmagRaw, beta_z=1.0 in the
    degenerate branch).
  9. The degenerate branch (`Bt -> 0`) of Roe-MHD set `beta_z = 1.0` unconditionally,
     which broke 2D MHD tests against their references (`IO/pydefix` at 2.5e-10 vs
     tolerance 1e-12, `MHD/OrszagTang` roe rec-2/3). Legacy 2D MHD problems were compiled
     with `COMPONENTS == 2`, where the Alfven modes were compiled out entirely, so the
     degenerate branch had no Alfven contribution; with `beta_z = 1.0` the runtime code
     injects a spurious Alfven flux with wave strength `eta ~ -(dV[Xt] + sBx/sqrt_rho*dV[BXt])`
     in every cell where Bt < 1e-9. Fixed by setting `beta_z = 0` when `ndim == 2`
     (with `dV[Xb] = dV[BXb] = 0` there, the Alfven wave strength is then exactly 0).
     `ndim == 1` keeps `beta_z = 1.0` (legacy `COMPONENTS == 3` at `DIMENSIONS == 1`,
     e.g. ResistiveAlfvenWave needs it), `ndim == 3` unchanged. Note the tangential
     normalisation in the non-degenerate branch is unaffected:
     `By/BtmagRaw == DSIGN(By)` exactly when `Bz == 0` (`sqrt(fl(x*x)) == |x|` in
     IEEE binary64), and `Btmag` vs `BtmagRaw` differ by at most one ulp, so the
     threshold branch cannot flip differently between them in practice.

## Validation status (2026-11-28)

- Builds clean (Werror) for 1D/2D/3D × HD/MHD × cartesian/polar/spherical × serial/MPI ×
  vectPot × single precision × ORDER 2/3/4; cpplint + pre-commit hooks pass.
- Final clean full-suite run (`/tmp/full-phase3-final.log`, after all phase-3 commits):
  **251 passed, 10 failed — and all 10 failures are in the pre-existing phase-2-base
  failure set** (verified by re-running them at `9ef37756`): the phase-1 Roe reference
  drift (`IO/pydefix*`, `MHD/OrszagTang-idefix.ini-rec-2/3*`, `MHD/AmbipolarCshock3D-rkl*`)
  and the `MHD/sphBragViscosity` macOS/libc++ build issue. **Zero phase-3 regressions.**
  An intermediate run (222 passed / 39 failed) had 23 phase-3-attributable failures, all
  root-caused and fixed (see "Bugs found" above), then re-run green (23/23).
- Update (2026-11-29, bug 9 above): the Roe-MHD degenerate-branch fix clears the
  remaining Roe-MHD reference drifts. Re-run after the fix: `IO/pydefix` 2/2,
  `MHD/OrszagTang` 64/64 (the rec-2/3 roe variants previously failing),
  `MHD/AmbipolarCshock` 2/2 (tol 0), `MHD/ResistiveAlfvenWave` 4/4 (tol 1e-14),
  `MHD/sod` 14/14 (tol 0), `MHD/sod-iso` 14/14, `MHD/AmbipolarCshock3D` 6/6,
  `MHD/LinearWaveTest` 16/16 — all pass.

## Known remaining issues (not phase-3 regressions)

- Phase-1 Roe-MHD reference drift (references encode the pre-COMPONENTS=3 solver) — resolved
  for the Roe solver by bug 9 above (degenerate-branch `beta_z` keyed on `ndim == 2`);
  no reference regeneration needed for the Roe-MHD tests.
- `test/MHD/sphBragViscosity` macOS/libc++ build failure (`std::cyl_bessel_j`) — pre-existing.
- `GEOMETRY` still compile-time (phase 4); `definitions.hpp` still carries it.
- Docs (`definitions.hpp.rst`) still mention DIMENSIONS (phase 5); de-template `Fluid<Phys>`
  and gtest override-path tests still pending.

## Gotchas for future phases

- Runtime `if` in a template recursion still instantiates → cap with `if constexpr`.
- `#if UNDEFINED_MACRO` silently evaluates to 0 → grep for leftover guards after removal.
- Declarations trapped in converted `if` blocks → hoist; check scope of every use.
- Never split multi-line expressions when fixing line length — wrap instead.
- `D_EXPAND(a, , c)` (empty middle arg) gates `c` on ndim==3, NOT the middle on >=2.
- FP association matters for tolerance-0 tests: `X = D_EXPAND(a,+b,+c)` must stay
  `X=a; X+=b; X+=c;`, never regroup through a ternary/temp.
