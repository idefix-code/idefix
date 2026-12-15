# stellar_irradiation

Irradiation of a passive, flared protoplanetary disk by a central star (Pascucci et al. 2004
setup) on a 2D spherical grid (`r in [1, 1000] AU`, logarithmically spaced; `theta in
[0, pi]`). The density is
`rho(R,z) = rho0 (500 AU/R) exp(-pi/4 (z/h)^2)` with `h(R) = 125 AU (R/500 AU)^1.125` and
`rho0` chosen so that a 550 nm ray through the midplane has `tau = 100`. All hydrodynamic
fluxes are zeroed (passive disk), so the temperature is set only by the irradiation source
term and the absorption/emission coupling.

Three opacity prescriptions are provided (`idefix_constant_kappa.ini`,
`idefix_userfunc_kappa.ini`, `idefix_usertable_kappa.ini`): a constant opacity, a user-defined
function, and Planck/Rosseland tables (`kappa_p.dat`, `kappa_r.dat`) pre-computed from the
RADMC-3D opacities of astronomical silicate (Draine & Li 2003, 0.12 micron grains). The
stellar irradiation flux `F_irr(r,theta)` of Eq. (irr_flux_stellar) — a 5800 K blackbody
attenuated by the radial optical depth — is supplied either as a pre-computed table
(`irr_flux.dat`) or as a constant opacity (`[Rad] irr ...`).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.7 ("Stellar irradiation", Figs. 10 and 11)**. It exercises the **irradiation flux term of Sect. 2.9**
(`-div F_irr` added to the energy equation, folded into the implicit step of Sect. 2.8 via
Eq. `conservation_energy_irr`) and the **built-in / tabulated opacity models** advertised in
the abstract and Sect. 2.1. The equilibrium temperature profile (hot surface layers, cold
midplane) agrees with a RADMC-3D Monte Carlo reference within ~5%; deviations grow at high
optical depth ("Mexican hat" in the midplane), attributed to beam crossing — the limitation
of M1 discussed in Sect. 3.7 (see also the half-moment method of Melon et al. 2025).
