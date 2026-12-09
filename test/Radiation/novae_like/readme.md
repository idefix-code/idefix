# novae_like

2D spherical (`r, theta`) viscous accretion disk around a central mass, in a nova-outburst-like
configuration: a `rho ~ R^{-2}` disk with a Gaussian vertical profile, temperature
`T0 = 1e5 K`, an explicit user-defined alpha-viscosity (`alphaMRI = 0.1`), central gravity
(`Mcentral = 5.4e-4`), and the radiation module with Kramers opacity and `chat/c = 1e-4`.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It is an application-style setup combining the M1
radiation module (split scheme of Sect. 2.4, implicit coupling of Sect. 2.8, reduced speed of
light of Sect. 2.7) with viscosity and gravity, in the spirit of the paper's stated main
application: protoplanetary and accretion disks (Sect. 2.1).
