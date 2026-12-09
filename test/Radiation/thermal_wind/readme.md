# thermal_wind

2D spherical (`r, theta`) disk corona around a `7 M_sun` central object, driven by X-ray
irradiation: the X-ray flux `F_X = L_star exp(-tau_X) / r^2` is computed from a radial column
density (`Column` class) with opacity `kappa_X`, and the energy source term includes Compton
heating/cooling, X-ray photoionization heating + recombination cooling, bremsstrahlung and
line cooling (recipes from Proga, Stone & Kallman 2000), with the ionization parameter
`xi = F_X / n_H`. A density floor and a Keplerian top boundary are imposed; the setup
launches a thermal (photoevaporative) wind off the disk. The `[Rad]` block is commented
out in `idefix.ini`: this is pure hydrodynamics with irradiation-style heating source terms,
not M1 radiation transport.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It uses the same **column-density / optical-depth
machinery as the irradiation flux of Sect. 2.9** (`F_irr` attenuated by `exp(-tau)`), here
applied to X-rays heating the gas directly instead of the `div F_irr` energy source term.
It is kept in `test/Radiation/` because it exercises the irradiation/heating infrastructure
that accompanies the M1 module.
