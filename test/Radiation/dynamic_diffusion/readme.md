# dynamic_diffusion

1D Cartesian setup for the **dynamic diffusion regime**: a hot Gaussian temperature pulse
(`T = T0 + (T1-T0) exp(-r^2/2w^2)`) embedded in an optically thick medium, advected at a
constant uniform velocity `v0`. The gas density is initialized so that gas and radiation are
in (radiation-modified) equilibrium with the pulse, so that photon diffusion and advection
act on comparable timescales.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It targets the regime discussed in **Sect. 2.1**: in
the dynamic diffusion limit (diffusion timescale ~ advection timescale), the
`O(tau beta)` term of the Lorentz transform of the source terms — which the paper neglects
because it is usually comparable to the numerical error — can become relevant. This test is
a probe of that neglected correction for advected optically thick structures.

(Work in progress: only `definitions.hpp` and `setup.cpp` are committed; no `.ini` file yet.)

## Not included in CI Example tests

Radiation examples deliberately left out of the smoke test (cannot run standalone for a few cycles)
due to no idefix.ini committed yet (work in progress).
