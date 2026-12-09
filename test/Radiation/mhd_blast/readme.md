# mhd_blast

2D Cartesian MHD blast wave with the radiation module switched on: a high-pressure region
(`prs_in = 1e3` inside `r < 0.1`) embedded in a low-pressure background (`prs_out = 0.1`),
with a uniform magnetic field `B0 = 28.2` along `x`, evolved with the HLLD solver.
Radiation variants use the HLL or HLLC radiation solver in the optically thin
(`kappa = 3.4e-7`, `*-thin.ini`) or optically thick (`kappa = 3.4`, `*-thick.ini`) limit,
with `chat/c = 1`. The file `idefix-norad.ini` is the same blast without a `[Rad]` block
(pure MHD reference).

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests. It is an RMHD smoke test checking that the
**MHD + radiation split-operator scheme of Sect. 2.4** (MHD step, then explicit radiation
transport of Sect. 2.5, then implicit source terms of Sect. 2.8) behaves sanely in a
dynamical problem with shocks. Comparing the `*-thin/thick.ini` runs with
`idefix-norad.ini` illustrates the point made in **Sect. 4**: the radiation module costs
only ~1.6x a pure MHD run.
