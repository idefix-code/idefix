# steady_state_sublimation

2D spherical disk slice (`r in [0.05, 10]`, restricted theta range) with a **dust sublimation
front**: a user-defined opacity (`MyKappa`, enrolled with `EnrollKappa`) switches between the
dust opacity `kappa_star = 1.3e3 cm^2/g` and the gas opacity `kappa_gas = 1e-3 cm^2/g` above
the density-dependent sublimation temperature `T_sublim = T_sub (rho/rhos)^{0.0195}`.
Stellar irradiation is applied through a user-defined `irr` function (stellar radius and
temperature `Rs`, `Ts`), and the alpha-viscosity switches between an MRI-active and a
dead-zone value around `T_MRI = 900 K`.

A Python driver (`steady_state_sublimation.py`, called through the `[Python]` block, with
`dump_io.py` for I/O) iteratively relaxes the disk to a steady state, starting from a
hydrostatic-equilibrium initial condition (`iterative.sh` runs the loop).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It combines two capabilities of the module described in
**Sect. 2.1 and Sect. 2.9**: **user-defined (userfunc) opacities** — here a physically
motivated sublimation switch — and the **irradiation flux term** (`-div F_irr` in the energy
equation, treated inside the implicit step), to model the inner rim of a protoplanetary
disk, the paper's main application.
