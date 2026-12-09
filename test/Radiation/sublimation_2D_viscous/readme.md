# sublimation_2D_viscous

2D spherical (`r, theta`) annulus (`r in [0.03, 10]` AU) of a viscous protoplanetary disk with
a dust-sublimation inner rim: user-defined opacities (`MyKappa` for absorption, `MyKappairr`
for the irradiation opacity) switch between `kappa_star` (dust) and `kappa_gas` above the
sublimation temperature `T_sublim`, and stellar irradiation (`Rs = 1.8e11 cm`,
`Ts = 4300 K`) enters through a user-defined `irr` function. An explicit user-defined
alpha-viscosity with an MRI/dead-zone transition at `T_MRI = 900 K` drives the accretion.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. Like `steady_state_sublimation`, it exercises the
**user-defined opacity** (`userfunc` kappa / `irr`, Sects. 2.1 and 2.9) machinery together
with the implicit radiation-matter coupling of Sect. 2.8, here evolved directly in time
(2D viscous disk) rather than through the iterative steady-state driver.
