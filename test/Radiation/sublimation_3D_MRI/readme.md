# sublimation_3D_MRI

Full 3D non-ideal RMHD disk: a spherical (`r, theta, phi`) MHD disk evolved with HLLD and
constrained transport in a phi wedge with static coarsening, including explicit
resistivity and ambipolar diffusion, central gravity, and a poloidal field configuration —
plus the radiation module with **user-defined sublimation opacities** (`kappa` `userfunc`:
dust/gas switch at `T_sublim`) and **user-defined stellar irradiation** (`irr` `userfunc`,
`Rs = 1.8e11 cm`, `Ts = 4300 K`), with `chat/c = 1e-3`. Density floor, temperature floor and
an Alfven-speed cap are applied as internal boundaries.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It is the most complete disk setup in this directory:
it combines the **MHD module** (as in the paper's conclusion, "compatible with the MHD
module"), non-ideal MHD effects, the **M1 radiation fluid** with the reduced speed of light
(Sect. 2.7), the **implicit source terms** (Sect. 2.8), and **user-defined opacities and
irradiation** (Sects. 2.1, 2.9) — modeling the sublimation front at the inner edge of an
MRI-active disk.
