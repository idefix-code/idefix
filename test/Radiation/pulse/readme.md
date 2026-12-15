# pulse

Propagation of a spherically symmetric radiation pulse in an optically thin medium.
The initial condition is `E_r = 4 pi B(T_r)` with
`T_r = T0 (1 + 100 exp(-r^2/w^2))`, `T0 = 1.05e-7 K`, `w = 5`, on a uniform gas
(`rho = 1`, `F_r = 0`) in thermal equilibrium with the radiation away from the pulse.
Physical units are `unit_v = c`, `unit_L = 1 AU`, `unit_rho = m_p`.

Several geometries are available through the `definitions-*.hpp` files:
1D/2D/3D spherical and 3D Cartesian, each in an optically thin ("thin": `kappa = 0`,
constant scattering `xi = 3.9e4 cm^2/g`) or thick ("thick": absorption included) variant,
with HLL or HLLC radiation solvers (`idefix-{hll,hllc}-{sph,cart}-{thin,thick}.ini`).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

This is the test of **Sect. 3.4 ("Pulses", Fig. 7)**: the pulse expands
spherically and its energy density decays as `1/r^2`; the Cartesian 3D profile along the
diagonal matches the 1D spherical reference, while the axial cut shows a grid artifact, and
the total energy is conserved to machine precision. The same 3D Cartesian setup is also
used for the **performance benchmark of Sect. 4** (cell updates per second on AMD MI250X/MI300).
