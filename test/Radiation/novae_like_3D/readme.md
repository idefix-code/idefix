# novae_like_3D

3D spherical (`r, theta, phi`) MHD disk with constrained transport (HLLD): a poloidal seed
field is imposed through a vector potential (plasma `beta = 1e4`), the density follows an
equilibrium profile, and the temperature transitions from a cool disk to a hot corona at
`Hideal = 4.5` scale heights. A density floor, an Alfven-speed cap, and a relaxation
("damping") zone near the inner radius `r = 1` are applied as internal boundaries; the phi
direction uses static grid coarsening. There is no `[Rad]` block: this is the pure-MHD
baseline for `novae_like_3D_no_damping_rad`.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It provides the MHD initial condition (MRI-active disk
with a net poloidal flux) on which the radiation module is switched on in the companion test
`novae_like_3D_no_damping_rad`, testing the MHD+radiation coupling highlighted in the paper's
abstract and conclusion ("The scheme is also compatible with the MHD module").
