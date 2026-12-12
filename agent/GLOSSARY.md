# Glossary

Project vocabulary for Idefix. Terms are defined by their *meaning*, not by how
they are implemented: no function names, file paths, or algorithm choices here.

## I/O and restart

### Dump
The binary snapshot of a running simulation (a `.dmp` file) from which a run can
be restarted at machine precision. A dump is a *restart artefact*, distinct from
the *plot* outputs (VTK, XDMF, slices), which are approximations intended for
human consumption rather than for resuming a computation.

### Restart
Resuming a run from a dump file. A restart must restore the simulation state
exactly; any state that is not in the dump is lost.

### Dump field
A single named quantity stored in a dump. It has a *name*, a *data type*, a
*rank* (number of dimensions) and a *shape* (extent along each dimension).
Anything that behaves like simulation state can be a dump field.

### Replicated field
A dump field whose value is **identical on every MPI rank**. Only one rank writes
it, and a reader needs no knowledge of the domain decomposition to interpret it.
Scalars and small lookup arrays are naturally replicated.

### Distributed field
A dump field that is **split across MPI ranks**, each rank holding one part of
the whole. The dump stores the whole; a reader must know the decomposition to
reassemble it, or to know which part belongs to which rank. Grid-based quantities
are naturally distributed.

### Serial record / Distributed record
The two ways a dump field can be laid out on disk. A *serial* record holds the
entire field in one contiguous run of bytes, written by one rank. A *distributed*
record holds the field as a whole but is written collectively, with each rank
writing the part it owns.

### Data type
The element type of a dump field (double, float, integer, boolean, 64-bit
integer, single- or double-precision complex). The data type of a field is part
of the file format and is preserved exactly across a round-trip; it is not
promoted or demoted.

## Grid and decomposition

### Domain decomposition
The splitting of the simulation domain across MPI ranks. Every decomposition
described here is *block decomposition*: each rank owns one contiguous block of
cells along one or more axes.

### Local size / global size
*Local* means the extent held by one rank; *global* means the extent of the whole
domain, i.e. the union over all ranks. Dump records always carry the **global**
size, because that is what a reader needs to interpret the file.

### Slowest-varying axis
The outermost index of an array in memory, i.e. the one that changes least
rapidly as one walks through the elements; the *first* index in C order. When a
non-grid array is distributed, it is split along this axis, so that each rank's
part remains one contiguous run of memory.

### Grid decomposition vs. array decomposition
Two decompositions that must not be confused. The *grid* decomposition is the
partitioning of the simulation domain along its three spatial axes, and it
defines a position for each rank within a three-dimensional topology. The
*array* decomposition is the partitioning of a non-grid array's slowest-varying
axis, and it is a flat, end-to-end split across all ranks in their linear order,
making no reference to the grid topology. A non-grid array therefore occupies the
same place in the file under every grid decomposition.

## Physics configuration

### Active dimensions
The number of spatial directions a run actually evolves (1, 2 or 3). A direction is
active when its `X?-grid` section is present in the input file.
_Avoid_: the `DIMENSIONS` compile-time macro.

### Geometry
The coordinate system of the grid: cartesian, cylindrical, polar or spherical. A
property of each run, not of the compiled binary.
_Avoid_: the `GEOMETRY` compile-time macro.

### Magnetic field evolution
Whether the run evolves the three components of the magnetic field (with constrained
transport) in addition to the gas. A run either evolves them or does not; there is no
partial evolution. _Avoid_: the `MHD` compile-time flag.

### Energy evolution
Whether the gas internal energy is a solved variable (adiabatic EOS) or the pressure
is slaved to the density through a fixed sound speed (isothermal EOS).
_Avoid_: the `HAVE_ENERGY` macro, `ISOTHERMAL`.

### Field slot
A fixed position in the state arrays reserved for one physical quantity (density,
momentum components, energy, magnetic field components). All slots always exist in
memory; a slot is never re-purposed for a different quantity.
_Avoid_: `NFLX`, `COMPONENTS` macro.

### Active field count
How many leading field slots a run actually evolves and stores. Slots beyond this count
are allocated but inert: no time integrator, state container or dump touches them.
_Avoid_: `Phys::nvar` as a compile-time constant.

### Gas fluid / dust fluid
The two kinds of fluid a run can contain: the gas (with pressure, possibly magnetized)
and pressureless dust species. Whether a given fluid is gas or dust is a property of the
run, not of the compiled code. _Avoid_: `DustPhysics` vs `DefaultPhysics` template
selection.

## Registration

### Registration
The act by which a piece of simulation state announces itself to the dump writer,
supplying a name and a description of its shape and type. Registration is what
defines the set of dump fields for a given run; therefore a field missing from
registration is silently absent from the dump, even if the state itself exists.
