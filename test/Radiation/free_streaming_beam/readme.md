# free_streaming_beam

2D oblique free-streaming beam on a Cartesian `[0,5] x [0,5]` grid with all opacities zero.
A beam with `E_r = 1e12` (background `E_r = 1e4`) is initialized in
`x in [0.5,0.6]`, `y in [0.3,0.44]` and propagates at 45 degrees
(`FR1 = FR2 = E_r/sqrt(2)`, see the `[Setup]` block, `Angle = pi/4`), with outflow boundaries
everywhere. The beam is injected through an internal boundary rather than the domain edge.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.2 ("Free streaming beam", Figs. 4 and 5)**, following Richling et al. (2001) and
Gonzalez et al. (2007). It checks multidimensional hyperbolic transport of the M1 system in
the free-streaming limit (`f -> 1`, all eigenvalues `-> cos(theta)`, Sect. 2.6) and
quantifies the numerical widening of the beam. It also demonstrates why the
**`f`-preserving reconstruction of Sect. 2.5** is needed: merely enforcing `f <= 1` on the
reconstructed faces makes the beam "explode", while the `f`-preserving scheme (used here,
`rad_limiter fpreserving`) propagates a straight beam with only a few percent widening.
