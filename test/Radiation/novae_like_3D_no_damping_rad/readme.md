# novae_like_3D_no_damping_rad

The `novae_like_3D_no_damping` 3D MHD disk **with the radiation module added**, restarted
from a dump (`dump.0241.dmp`) of the pure-MHD run. Radiation energy is initialized in LTE
with `FR1 = ER`, a radiation-energy ceiling (`Tceiling`) and a constant scattering
`xi = 0.34` are enforced, and `chat/c = 5e-2`. Three opacity configurations are provided:

- `idefix_kappa_constant.ini`: constant Planck/Rosseland opacities;
- `idefix_kappa_kramers.ini`: Kramers law;
- `idefix_kappa_usertable.ini`: tabulated opacities read from `kappa_p.dat` / `kappa_r.dat`.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests, but it directly exercises two features advertised in the
abstract and **Sect. 2.1**: the choice between **built-in opacity models (constant, Kramers)
and user-supplied tabulated opacities** (`usertable`), and the **compatibility of the M1
radiation fluid with the MHD module** within the single templated `Fluid<>` framework of
Sect. 2.3 and the split scheme of Sect. 2.4.
