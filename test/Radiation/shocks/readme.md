# shocks

1D radiative shock tests (Ensman 1994 setup) on `x in [0, 7]` (`7e10 cm`), with constant
density `rho = 7.78e-10 g/cm^3`, temperature `T = 10 K`, `mu = 1`, `Gamma = 7/5`, constant
absorption opacity `kappa = 0.39 cm^2/g` and no scattering, so the domain is optically
thick (`rho kappa L ~ 20`). A rightward-moving shock is driven by inflowing gas at the
right boundary (`userdef`) against a reflective left boundary:

- **subcritical**: `vx1 = -6 km/s` (`*_sub.ini`), post-shock temperature too low for the
  radiation to strongly pre-heat the precursor;
- **supercritical**: `vx1 = -20 km/s` (`*_super.ini`), where the precursor is heated up to
  the post-shock temperature.

Each regime is run for several reduced speeds of light `chat/c = 1, 1e-2, 1e-4`
(suffixes `c1`, `c001`, `c00001`), with HLL or HLLC radiation solvers.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.5 ("Shocks", Fig. 8)**, following Ensman (1994),
Hayes et al. (2003), Gonzalez et al. (2007) and Melon et al. (2021). Radiative shocks
redistribute the post-shock thermal energy back into the pre-shock gas, producing the
precursor temperature `T_-` and the spike `T_+` ahead of the front. Because light-matter
interaction is involved, these are the paper's main tests of the **reduced speed of light
approximation (Sect. 2.7)** and its artificial energy loss
`Delta(E + E_r) = (1 - chat/c) Delta E_r`: the subcritical solution only departs from the
`chat/c = 1` reference at `chat/c = 1e-4`, while the supercritical one already departs at
`chat/c = 1e-2`. They also exercise the **implicit coupling scheme of Sect. 2.8** in the
optically thick regime.
