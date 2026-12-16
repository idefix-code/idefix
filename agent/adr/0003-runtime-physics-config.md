# ADR 0003 — Physics selection becomes runtime configuration

## Status

Accepted (2026-11)

## Context

Five compile-time macros — `COMPONENTS`, `DIMENSIONS`, `GEOMETRY` (set per problem in
`definitions.hpp`), `HAVE_ENERGY` (derived from `ISOTHERMAL`), and `MHD` (from CMake
`-DIdefix_MHD`) — guard roughly 640 preprocessor sites across 63 files in `src/` and
derive the field-index layout (`RHO`/`MX*`/`ENG`/`BX*`/`NFLX`) in `idefix.hpp`. Every
combination (HD/MHD × isothermal/adiabatic × 1D/2D/3D × 4 geometries) needs its own
compilation; the test suite encodes this via per-directory `definitions.hpp` files and
`Idefix_MHD=ON`.

## Decision

These macros are replaced by a **runtime physics configuration** read from the input
file, carried as a device-copyable POD (`PhysicsConfig`) passed by value into kernels:

- `COMPONENTS` is fixed to 3; the `EXPAND`/`SELECT` code-generation macros disappear.
- Field **slots** are fixed (`RHO=0, MX1..3=1..3, ENG=4, BX1..3=5..7`) and **all slots are
  always allocated** in memory; a runtime count (`nvar`) says how many are *active*.
  Loops that mean "physical fields" use `nvar`, and `StateContainer`/dump code is bounded
  by the active count, so inactive slots are never evolved or stored.
- `MHD` and `HAVE_ENERGY` become runtime flags; the EOS is chosen at runtime
  (`eos = adiabatic|isothermal`) as a **tagged POD without virtual dispatch** (it is
  called inside device kernels). Custom `EOS_FILE`s stay compile-time behind a
  `custom` tag.
- `DIMENSIONS` becomes a runtime `ndim`, derived implicitly from which `X?-grid`
  sections are present (no `X2`/`X3` → 1D; no `X3` → 2D; else 3D). Loops use `dir < ndim`;
  the `AVERAGE_3D_*`/`D_EXPAND`/`IOFFSET` macro family becomes clamp-based inline
  helpers/runtime loops; fixed-size containers that used `DIMENSIONS` as a template
  argument use 3.
- `GEOMETRY` becomes a runtime enum; branch-heavy functions are split into one variant
  per geometry, dispatched once per launch (no inheritance unless a class gets unwieldy).
- The runtime configuration lives in the **extended `Physics` class** (`physics.hpp`),
  parsed once in `main.cpp` right after `Input` (no new ini block; `[Grid] geometry`,
  `[Hydro] mhd` / `eos`), threaded into `Grid`/`DataBlock`, and passed by value into
  kernels. **All** properties are runtime, including whether a fluid is dust: the
  `Fluid<Phys>` template parameter is removed in favour of a single `Fluid` class that
  reads its `Physics` object (`dust` flag, `mhd`, `pressure`/`eos`, `nvar`, …).

The change is **phased**, each phase validated by the full test suite, in this order:
1. `COMPONENTS=3`, 2. runtime `MHD`/`HAVE_ENERGY`, 3. runtime `DIMENSIONS`,
4. runtime `GEOMETRY`, 5. runtime reconstruction order (`ORDER`, now `[Grid] reconstruction`
— see the addendum below and ADR 0004), 6. build cleanup (drop `-DIdefix_MHD` and the
macros from `definitions.hpp`). There is **no fallback to the legacy macros**: each phase
updates the affected tests in place — runtime options added to each test's `.ini`, macros
removed from its `definitions.hpp`, `testme.json` adjusted where needed. The directory
organisation under `test/` is unchanged; each test still builds its own executable.

## Alternatives considered

- **Template dispatch** (`template<bool Mhd, bool Energy, int NDim, Geometry G>` with all
  combinations instantiated in one binary): zero runtime cost, but heavy template
  plumbing through every kernel and longer compiles. Rejected for now; runtime branches
  are accepted, and templating is reserved for spots where profiling later shows a real
  hotspot.
- **Dynamic field layout** with runtime-computed indices: rejected — indices are used
  everywhere inside kernels; fixed slots keep `Vc[BX1]`-style access compile-time and
  keep dump field names (hence restarts) stable.
- **Keeping geometry compile-time**: rejected — 247 guard sites; a runtime enum with
  per-geometry kernel variants keeps the code readable.

## Consequences

- One binary runs every configuration; the input file alone selects the physics.
- Runtime `if` branches inside kernels are accepted; where a function would become
  unreadable with branches, it is split into one version per case.
- Inactive field slots are not allocated, so `StateContainer`/dump code that iterates
  over the array extent automatically skips them.
- Restart dumps keep working: field names are unchanged, and a restart whose runtime
  configuration differs from the dump's fails with an explicit error instead of
  mis-reading.
- During the transition the old macros only supply defaults; no `#if` on them remains
  in `src/` once the corresponding phase lands.

## Addendum (2026-12) — reconstruction order joins the runtime configuration

The phase-5 slot originally reserved for build cleanup is now taken by the reconstruction
order: `ORDER` (CMake `-DIdefix_RECONSTRUCTION`) becomes `[Grid] reconstruction =
constant|plm|limo3|ppm`, an enum carried in the runtime `Physics` configuration and turned
into a compile-time tag only in the flux and constrained-transport EMF kernels (same
tag-dispatch pattern as `KernelPhysics`). `HIGH_ORDER_FARGO`, previously derived from
`ORDER >= 3`, becomes the independent `[Fargo] highOrder` runtime key. The build & docs
cleanup moves to phase 6. Full design, test migration (per-order ini files, reference
renames) and validation gate: **ADR 0004** (`0004-runtime-order.md`). The principle of this
ADR extends to it unchanged: the input file alone selects the configuration, tests are
updated in place, and no fallback to the macro is kept.
