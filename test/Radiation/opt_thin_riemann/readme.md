# opt_thin_riemann

1D optically thin radiative "shock tube" tests on a Cartesian grid `x in [-20, 20]` with all
opacities set to zero, so that only the hyperbolic part of the radiation moment equations
(Eqs. 3–4 of the paper) is exercised. Two Riemann problems are run (selected through the
`[Setup]` block of the `.ini` files):

- `idefix-*-1.ini`: discontinuity in the tangential flux, `ERL=ERR=1`, `FR1=0`,
  `FR2L=0.5`, `FR2R=0` (reduced flux `f=1/2`, intermediate regime).
- `idefix-*-2.ini`: shock along `x` in the free-streaming limit (`f=1` on both sides):
  `ERL=0.1`, `FR1L=0.1`, `ERR=1`, `FR2R=1`.

Both produce the expected three-wave pattern (left-facing shock, contact-like discontinuity
propagating at `lambda_2`, rightward wave). HLL and HLLC radiation Riemann solvers are
available (`idefix-hll-*.ini`, `idefix-hllc-*.ini`).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.1 ("Optically thin shock tube tests", Figs. 1–3)**, following Melon et al. (2019). It validates the radiation Riemann
solvers and signal speeds of **Sect. 2.5–2.6**, and in particular the paper's
**`f`-preserving reconstruction** (Eq. for `F_{r,f}` in Sect. 2.5): the second test shows that
the "PLUTO" flat reconstruction produces spurious oscillations in the free-streaming limit,
while LimO3 overshoots at the shock — motivating the `f`-preserving limiter used here
(`rad_limiter fpreserving`). The L1 error of `E_r` scales as `N^{-1/2}`, as expected for
shock solutions.
