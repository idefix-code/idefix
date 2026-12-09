# novae_like_3D_no_damping

Same 3D spherical MHD disk as `novae_like_3D` (HLLD + constrained transport, poloidal seed
field from a vector potential, disk/corona temperature transition, density floor, Alfven
speed cap, phi coarsening) but **without the inner damping/relaxation zone** near `r = 1`,
at higher resolution in `r` and `theta`. Pure MHD (no `[Rad]` block).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It is the undamped MHD reference run used as the
starting point (via a restart dump) for the radiative counterpart
`novae_like_3D_no_damping_rad`, so that the effect of the radiation module on the MHD disk
can be isolated.
