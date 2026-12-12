# shadow

2D Cartesian shadow test on a `1 cm x 0.3 cm` box (`140 x 40` cells). A beam at radiation
temperature `T_inj = 1740 K` is injected from the left boundary in the free-streaming limit
(`FR1 = ER`), while the bottom boundary is reflective. The domain contains an opaque
spheroid (`rho1 = 1e3 g/cm^3`, semi-axes `(0.1, 0.06)` cm) embedded in a tenuous background
(`rho0 = 1 g/cm^3`), with a Kramers opacity
`kappa = 0.1 (rho/rho0) (T/290 K)^{-3.5}` cm^2/g making the spheroid optically thick and the
rest of the domain optically thin. The gas starts in thermal equilibrium at `T = 290 K`.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the benchmark of **Sect. 3.3 ("Shadow", Fig. 6)**, from Hayes et al. (2003),
Gonzalez et al. (2007) and Melon et al. (2019). It shows that the **M1 closure retains
directional information** (unlike FLD), producing a sharp shadow behind the opaque obstacle.
It also exercises the **implicit radiation-matter coupling of Sect. 2.8** (the 2x2 matrix
inversion): with emission terms included the shadow is more diffuse and shows an overshoot at
the shadow edge, consistent with Gonzalez et al. (2007) and Skinner & Ostriker (2013).
