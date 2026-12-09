# crossing_beams

2D Cartesian `[0,5] x [0,5]` box with all opacities zero, in which two oblique free-streaming
beams (`E_r = 1e12` on a `1e4` background) are injected through an internal boundary for
`t < 100`: one entering at `y in [0.3, 0.44]` with flux at `+45°`, the other at
`y in [4.56, 4.7]` with flux at `-45°`. Outflow boundaries everywhere. The beams cross in
the middle of the domain.

## Link to the method paper

Method paper: Scepi & Lesur (2026), *A nonrelativistic radiative transfer module for Idefix*,
A&A 711, A134 ([SciX](https://scixplorer.org/abs/2026A%26A...711A.134S/abstract)).

Not one of the paper's Sect. 3 tests, but a direct complement to the discussion of
**Sect. 3.7**: when two beams cross, the radiation flux nearly cancels (`f -> 0` locally) and
the M1 closure — which keeps only the first two moments — cannot represent the
counter-propagating fields exactly. This test probes that known beam-crossing limitation of
the M1 approximation (for which Melon et al. 2025 proposed the half-moment method), in the
same spirit as the free-streaming beam test of Sect. 3.2.
