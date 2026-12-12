# diffusion_disk

Radiative diffusion along the vertical extent of a disk: a 1D Cartesian slice `x in [-1, 1]`
(200 cells) of a disk in hydrostatic equilibrium,
`rho(x) = rho0 exp(-x^2/2H^2) + rho_min`, with `H = 0.05 R` at `R = 5 AU`, constant
temperature `T0 = 1000 K`, `mu = 2.35`, `Gamma = 1.41`. All velocities are zero and the
hydrodynamic mass/momentum/energy fluxes are explicitly zeroed, so the structure is held
fixed and the energy evolves only under radiative cooling and a constant viscous heating
source `S_E = (9/4) alpha Omega_K c_s^2 rho` with `alpha = 1e-3` (user source term).
Radiation boundaries impose LTE (`E_r = a_R T0^4`) and zero-gradient flux. Runs are done
for `chat/c = 1e-2` and `1e-4` (`*-c001.ini`, `*-c0001.ini`) with HLL or HLLC.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.6 ("Vertical diffusion", Fig. 9)**, after
Melon et al. (2021). It probes the **diffusion limit of the M1 system** (`f -> 0`,
eigenvalues `-> ±1/sqrt(3)`, Eddington limit — Sect. 2.6) including the
**signal-speed correction `4 chat / (3 tau_cell)` of Sect. 2.6** that avoids excessive
numerical diffusion in optically thick cells. The steady state is compared to a
semi-analytical solution; the relative L1 error on the flux is ~1e-3, independent of
`chat/c`, which only changes the time needed to reach equilibrium.
