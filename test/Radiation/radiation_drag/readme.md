# radiation_drag

Minimal 1D setup (periodic, two cells) for the radiation force on the gas: a uniform medium
with gas pressure `P`, density `rho` and constant velocity `v = 9.48e9 cm/s`, coexisting
with a uniform radiation energy `E_r = BigP * P` (parameter `BigP`), with absorption and
scattering opacities `kappa = xi = 0.1` and `chat/c` set through the `BigC` parameter. The
mass flux and the radiation energy flux are zeroed at the boundary.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It isolates the **momentum source term `G = chi rho F_r`
of the gas momentum equation (Sect. 2.1, Eq. 2)**: with a non-zero radiation flux in the
frame of the moving gas, the radiation exerts a drag/force on the fluid, and the test checks
that this coupling term is correctly applied in the split scheme of Sect. 2.4.
