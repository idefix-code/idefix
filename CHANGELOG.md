# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]
### Changed

- the reconstruction scheme is now a runtime option: `[Grid] reconstruction = constant|plm|limo3|ppm`
  (default `plm`) replaces the compile-time `-DIdefix_RECONSTRUCTION` CMake option and the `ORDER`
  preprocessor macro; one binary now runs every order (ghost cells are still 3 for `ppm`, 2 otherwise).
  The order is stored as an integer `reconstruction` field in restart dumps; restarting at a
  different order warns and continues
- `[Fargo] highOrder = yes|no` selects the PPM/PLM Fargo advection scheme at runtime, independently of
  `[Grid] reconstruction` (the `-DIdefix_HIGH_ORDER_FARGO` CMake option now only sets the default)

### Removed

- `-DIdefix_RECONSTRUCTION` CMake option and the `ORDER` macro (set `[Grid] reconstruction` in the
  input file instead)

## [2.4.0] 2026-09-23
### Changed

- bump up Kokkos to 5.1. As a result, Idefix now requires a C++20-compatible compiler (#384)
- improve Kokkos 5 performances on AMD targets (#402)
- make MPI gpu-direct optional with a device-host fallback transfer path (#389)
- refactor communication packing/unpacking in Axis and ConstrainedTransport using Buffer and BoundingBox (#385)
- move CheckNan to the end of loop stages in TimeIntegrator (#403)
- keep inter-cell flux in every direction for analysis (#337)
- update CI/tooling and dependencies  (#371,#372,#377,#383,#390,#392,#393,#400)
- update copyright headers across the project (#410)

### Fixed

- fix div(B) check robustness (#369)
- fix segfault when using UCT_HLL with DIMENSIONS < 3 (#386)
- fix coarsening + viscosity CFL condition violation (#397)
- fix issues when linking parallel HDF5 with CMake (#391)
- restore Ctrl-C handling when pydefix is active (#388)
- ensure shearing-box tests also analyse magnetic field B (#412)
- fix security settings in CI jobs (#373)

### Added

- enable parsing of 1D column data and interpolation in functional space using `LookupTable` (#401)
- add conservation tests to OT and OT3D (#407)
- add/improve `testme.json` validation in tests  (#378, #394, #405)
- add documentation for pydefix usage in virtual environments (#365)
- add compiler informations in the logs and in stdout (#402)


## [2.3.0] 2026-04-21
### Changed

- fixed a bug that could lead to diverging results around the spherical axis in non-ideal MHD in 2.5D and 3D (#356)
- refactor of the MPI exchange routines and boundary routines to avoid buildup of roundoff errors at domain faces/edges that could lead to the sudden burst of div(B) or incoherences between MPI sub-domains (#357)
- fixed a bug that could lead to compilations error when targetting AMD APUs (#359)
- fixed a bug that led to the generation of incorrect subviews in 2.5D with vector_potential enabled (#362)
- fixed a bug that could lead to memory corruption when using the UCT_HLLD emf reconstruction scheme and DIMENSIONS < COMPONENTS  (#363)
- reorganise the test to separate specific IO tests from physics tests (#367)

### Added
- magnetic vector potential is now accessible from pydefix when enabled (#361)
- use ccache in the test suite to reduce the runtime of continuous integration (#364)
- automatically detects pybind11 path with cmake when using pydefix (#367)
- skeleton to run the test suite with pytest (#366)


## [2.2.02] 2025-10-18
### Changed

- Added a module to add explicit units (#338)
- fixed a bug that could lead to incorrect profiling information on non-blocking cuda loops (#341)
- fixed a bug that could lead to incorrect energy budget when shearing box and fargo were both enabled (#346)
- fixed a bug that led to incorrect BX2 reconstruction when axis is not used on both sides of the domain (#345)
- fixed a bug that led to incorrect reflective boundary conditions on B when DIMENSIONS < 3 (#345)
- fixed a bug that led to incorrect dust stopping time when the adiabatic equation of state is used with "size" drag law (#353)
- fixed div(B) normalisation to avoid "too large div(B)" errors when this is actually due to nulls in |B|
- fixed insecure github actions settings (#373)

### Added

- documentation for the continuous integration (#354)

## [2.2.01] 2025-04-16
### Changed

- Fix a bug that led to instabilities in the RKL scheme with very small grid spacings (#323)
- Fix a bug that prevented Idefix from running with Sycl backend (required on Intel GPUs) (#331)
- Fix an error that led to incorrect electrical current regularisation around the polar axis in non-Ideal MHD  (#333)
- Improve div(B) checks with a dimensionless implementation, avoiding too large divB errors in grids with large stretch factors (#334)

### Added

- Time-Implicit drag for multiple dust species, preventing small time steps for strongly coupled dust grains (#321)
- Collisionless heat flux added to the Braginskii module (#317)
- New global `idfx::DumpArray` debugging function to dump any Idefix array into a numpy array that can read from python (#318)
- Automatic benchmark plots in the documentation (#319)
- More CI tests of grid coarsening (#329)
- Dump outputs based on wallclock time (#335)


## [2.2.00] 2025-01-17
### Changed

- Fix a bug that could lead to a segmentation fault when MHD+Fargo+MPI (with X3 domain decomposition) are all enabled (#295)
- Fix a bug that could result in an incorrect magnetic field when initialising B from the vector potential in non-axisymmetric spherical geometry (#293)
- Fix a bug that could result in Idefix believing the MPI library is not Cuda aware for some versions of OpenMPI (#310)
- Ensure that the behaviour in 1D Spherical geometry is identical to Pluto (#291)

### Added

- Add the python interface "pydefix", allowing users to initialise and analyse Idefix simulations live from Python without writing any file (#277)
- Add the native Idefix coordinates in VTK file to simplify postprocessing (#292)
- Add code testing on CPU targets using gcc and Intel Oneapi (#300)


## [2.1.02] 2024-10-24
### Changed

- Fix a bug that could lead to corrupted VTK file when using single precision arithmetic (#255)
- Fix a bug that could lead to incorrect central mass gravitational potential upon restart (#287)
- Changed the way magnetic field is reconstructed when using grid coarsening to reduce roundoff errors on div(B). This can have an impact on the results of models using grid coarsening+MHD (#284)
- Ensure that XDMF outputs are precision agnostic (#261)
- Bump up Kokkos version to 4.4.01 (#289)
- Check that writes are successfull in serial, otherwise throw an error (#260)
- Ensure that shock flattening flags can be modified by user (#260)
- Throw an error when user enables Fargo without enough DIMENSIONS (#250)
- Fix linting errors following upgrade to cpplint 2.0 (#278, #279, #281)
- Update idfx_io to numpy 2.0 (#283)

### Added

- Allow the user to define the grid and boundary conditions only on active dimensions (#274)
- Configuration for Nvidia H100 on Jean Zay in the documentation


## [2.1.01] 2024-06-20
### Changed
- Fix a bug that could result in too restrictive timesteps when resistivity is enabled (#244)
- Fix documentation for reflective boundary conditions (#246)
- Changed performance metric: the performance is now measured per MPI process (and not globally) (#249)
- Remove documentation for replace_idefix_source, as this can't work for .hpp file (#248)

### Added
- Kokkos execution space configuration is now shown on startup (#248)
- Add CUDA_MALLOC_ASYNC flags in Jean Zay documentation to deal with MPI issues when using Kokkos 4.3 (#248)
- Add a description and link to documentation in readme (#248)
- Add indicative expected performances in documentation (#249)

## [2.1.0] 2024-05-10
### Changed
- VTK slices are automatically produced along with standard VTK when an emergency abort is triggered.
- Bump up Kokkos version to 4.3.01
- Add compile time info on startup

### Added
- DumpImage can load dump and distribute dump in memory, following the domain decomposition used in the current simulation
- Vtk slices now show all of the fluids (not only hydro)


## [2.0.5] 2024-03-29
### Added
- implement per-fluid flux boundary conditions (experimental) following a suggestion from Paul Segretain (#235)
- measure and warn user when a significant MPI imbalance is detected, possibly indicating a failing node (#236)
- add the possibility to write dumps following a real time (i.e. wall clock time) periodicity (#236)
- detect some overflows in VTK output routines for very large domain sizes (#236)

### Changed
- fix the dump reading routines to allow the code to restart with embedded planets from dumps generated by idefix v1.x (#229)
- fix a potential segfault bug that could show up when gridCoarsening and MHD are enabled with DIMENSIONS=2 (#230)
- fix a bug that could result in incorrect magnetic diffusion (Ohmic or AD) when grid coarsening is enabled (#233)
- fix a bug in the reconstruction of BX2s when axis boundary is activated that could result in roundoff errors when different MPI decomposition are used (#234)
- fix compiler warnings when single precision is used on some recent HIP compilers

## [2.0.4] 2024-01-16
### Changed
- fix potential segfault in slices
- ensure that Fargo also advect passive tracers
- fix reflective boundary conditions on the right of the domain (#225)

## [2.0.3] 2023-11-24
### Changed
- fix and improve slice VTK outputs (#211)
- improve std::filesystem compatibility with old stdlibc++ (#210)
- cleanup planet test (#212)
- allow the use of IdefixHostArrays as inputs for the LookupTable class (#214)
- use Felker & Stone (2018) PPM scheme when using HIGH_ORDER_FARGO in place of Colella & Woodward (1984) (#218).
- fix a bug that could result in segfaults when reading a restart dump, in particular in 1D problems with MPI (#219).
- fix a bug preventing compilation on gcc 9.3.0 (#220)

## [2.0.2] 2023-11-6
### Changed
- fixed compilation issues with gcc 8.x (#205)
- fixed resistive Alfvén wave test with MPI domain decomposition (#207)

## [2.0.1] 2023-10-26
### Changed
- fixed a bug in the self-gravity module introduced in #194 that resulted in instabilities when used in combination with MPI (#202).

## [2.0.0] 2023-10-23
### Changed
- Reorganisation of class instances embedded in datablocks to allow for multi-fluid problems using a generalised template class "Fluid" that replaces "Hydro". Most instances (like data.hydro.Vc) have been replaced by pointers (e.g data.hydro->Vc) (!307).
- RKL scheme now correctly takes into account grid coarsening when estimating the timestep of parabolic terms (!254)
- fixed a bug in the evaluation of gravitational forces from the gradient of the potential in regions where grid coarsening is enabled (!267)
- The CI tests now include a "non-regression" test that validate the code outputs *at machine precision*. This comes in addition to the "standard" test that validate the code against known analytical solution (at truncation precision). Each test now contains a testme.py script that does the full validation (documentation will come, for now use testme -help). (!311)
- use PPM reconstruction for 2D Riemann solvers in Emf Computation when PPM is required by the user.
- the MPI routines have been refactored to guarantee reproductibility at machine precision independently of the domain decomposition. This implies that normal B field component are now exchanged between neighbouring processes. (!308)
- allow the user to specify a particular output directory for vtk and dmp files (!339)
- the -restart option without any number now loads the latest generated dump file, and not the last dump in the directory (!353)
- fixed a bug that resulted in erroneous momentum and energy fluxes when using the combination of Fargo and Viscosity in non-cartesian geometries. (!267)
- fixed a bug in shock flattening that resulted in loss of conservative properties when using periodic boundaries and/or MPI domain decomposition (!275)
- fixed a bug due to a missing curvature term in the viscosity stress tensor in spherical geometry (!343)
- fixed a bug that led to an incorrect heating rate when both fargo and viscosity were enabled (!333)
- fixed a bug in emergency vtk outputs that could lead to an MPI deadlock when the user did not enable VTK outputs (!274)
- fixed a bug that could result in MPI deadlocks when an exception is thrown by a single MPI process in the integration loop (!266)
- fixed a bug in shock flattening that could lead to the breakup of conservation properties (!275)
- fixed a bug in LookupTable that could lead to incorrect interpolation (!286)
- fixed a bug that prevented to compile on HIP backend (!291)
- fixed a bug that prevented idefix without vector potential to restart from dumps created with vector potential (!306)
- fixed a bug that led to race condition when using GPU offloading, axis boundary condition and domain decomposition along X3 (!309)
- fixed a bug that led to inconsistent results with MPI and UCT_HLLx EMF reconstruction schemes (!310)
- fixed a bug that could result in .dmp file duplication on restart (!354)
- Moving development onto github.com. Some references to merge requests will likely be lost.
- fixed a bug in v2.0 developement branch that resulted in broken dump files when MHD was enabled with DIMENSIONS<3 (#174)
- IDEFIX_Debug now automatically introduce Kokkos::fence at the end of each idefix_for, enforcing synchronisation between host and device when debugging (#188)
- Do not use git lfs anymore due to bandwidth restrictions imposed by github (#183)
- use proper cell centroid PLM reconstruction when using non-cartesian coordinates (#196)
- fixed a bug that could lead to low (O(1e-10)) leakage of conserved quantities along the axis (#196)
- changed radial pressure curvature term so that machine precision balance is achieved for constant pressure flows in every geometry (#196)

### Added
- Self-gravity (!186)
- Multi-dust species as pressureless fluids (!336)
- Passive tracers (!341)
- Planet module (planet migration, planet-planet integration) (!278)
- Custom equation of states (#185)
- Sliced VTK files (beta version) (#195)
- Check that the MPI library is GPU-aware when using a GPU backend (!262)
- An optional user-defined Setup destructor can now be defined (!260)
- performance improvement on CPUs by cleaning loops and rewriting EMF reconstruction (!281)
- The tolerance on div(B) allowed by the code can now be set at runtime (!292)
- Nan detection is now performed every 100 integration loops by default so as mitigate performance impact on CPUs (!292)
- It is now possible to build a stretch grid from a logarithmic grid section, and not only a uniform grid section (!304)
- Shock flattening can now be used in combination with LimO3 slope limiter (!312)
- XDMF output format (optional, requires HDF5 library on the host machine) (#13)
- new -profile option to perform on-the-fly profiling without requiring Kokkos Tools (#188)
- -v and -h options to show version and list of accepted arguments


### Removed
- auto-tuning was removed as it was preventing auto-vectorisation on Intel compilers. Loop tuning are now set at compile time (!281)


## [1.1.0] 2022-09-07
### Changed
- use buffers for mpi axis exchanges to improve performances on GPUs (!195)
- slight optimisation of the cfl estimation for parabolic terms by using the maximum diffusion coefficient instead of the sum of all of the diffusion coefficients (makes a difference when several explicit parabolic terms are used simultaneously) (!176)
- use input::Get<T> and input::GetOrSet<T> instead of the old input:GetInt, input:GetReal... the new functions have a better error handling, and also allows explicit default values. (!208, !179)
- ensure that error messages are sent to std::cerr using a dedicated stream (!179)
- added a parameter check_nan to control the periodicity of Nan checks in the time integration (!191)
- added exception handling for the time integration, which saves a final vtk when a error is detected in the time integration loop (!190)
- fixed a bug in the test shearing box setup which led to memory corruption and incorrect pressure when ISOTHERMAL approximation was disabled (!190)
- make RKL faster when running in 3D with MHD diffusion terms by skipping the evolution of cell-centered fields (!215)
- fixed the many warning messages when compiling on CUDA (!229)
- improved spherical axis regularisation in full 3D (!245)
- improved PPM scheme by using Peterson & Hammet (2013) formulation (!251)

### Added
- single precision version is validated and fully operational. Can be enabled from cmake. (!197)
- isotropic thermal diffusion (anisotropic diffusion in MHD will come later) (!176)
- fixed a bug in 1D+1D in spherical geometry (!175)
- fixed a bug in calcCurrent which led to incorrectly computed currents on non-uniform grids (!206)
- Increase the efficiency of abort checks using MPI_Bcast instead of MPI_Allreduce (!174)
- allow the user to integrate the magnetic vector potential instead of the field to reduce the accumulation of roundoff errors on div(B) (experimental feature, can be enabled at config time) (!177)
- allow for domain decomposition along X3 with axis boundary condition and 2pi azimuthal domains (!182).
- addition of stateContainers to automatically evolve variables in multi-step time integration (!191)
- added a class to use easily lookup tables in idefix_for constructs (class LookupTable) (!213, !198, !178)
- added a shock flattening module (!219)
- added a grid coarsening module to increase the explicit timestep in heterogeneous grids (!246)
- added the linear wave test of Gardiner & Stone (2005) (!251)

## [1.0.0] 2022-01-13
### Changed
- enforce positivity of the Limo3 reconstruction scheme for density and pressure (when applicable) by reverting to second order in extreme cases. This makes LimO3 more stable.
- fixed a bug which resulted in a failure at detecting NaNs on some GPU architectures
- Fargo module has been moved to a class that belongs to the datablock, not to hydro (this is for future applications with dust+fargo). Use the [Fargo] block in your input file to define properties of the fargo module.
- gravity is now handled in a specific class, so that new gravity modules (e.g. self-gravity) can be handled automatically. Use the [Gravity] block in the input file to define properties of the gravity class (this includes user-defined potential and bodyforce).
- Nan detection is now explicit on all MPI processes
- fixed a bug which resulted in the generation of output files at each timestep when the output frequency was reduced at a restart.
- fixed a bug in VTK outputs which produced wrong grids in 1D spherical geometry.
- fixed a bug in VTK and dump outputs with MPI which resulted in garbage at the end of some files when vtk and dmp were overwritten.
- fixed a bug in Datablock initialisation which could lead to memory corruption
- fixed a bug in axis regularisation which could lead to memory corruption.
- reconstruction is now set by cmake and not in definitions.hpp (ORDER parameter). For backward compatibility, if definitions.hpp sets an ORDER, it supersedes the user choice in cmake.
- the examples in the ``test`` directory that can't be validated by the standard CI test (because of the lack of a quantitative validation test) are now handled separatly in an `Examples` queue: they are only compiled and run for a few cycles, looking for errors.
- refactor the MPI class so that it is more general than just for hydro objects.

### Added
- piecewise parabolic reconstruction (PPM)
- coding style guidelines in the documentation
- it is now possible to automatically enable cmake options (e.g. MHD) in each problem directory using set_idefix_property and enable_idefix_property in the problem's CMakeLists.txt.
- the Gravity class now handles automatically central potential wihtout needing to define your own user-defined potential. Use ``potential   central`` in the [[Gravity]] block of your input file.
- new -nolog, -nowrite, -maxcycles and -Werror command line arguments. Check the documentation for their usage.
- new ``Idefix_DEBUG`` cmake option to trigger debugging features (live call stack+array bound checks).
- Fargo now supports domain decomposition in the azimuthal direction.

### Removed
- configure.py support and related functions.

## [0.9.1] 2021-10-27
### Changed
- fixed a bug in stretch grid, which led to incorrect grid spacing in s+ grids. This might break the restart of MHD runs from dumps created from previous versions.
- fixed a bug in boundary conditions which could lead to memory corruption when COMPONENTS < DIMENSIONS in MHD

## [0.9.0] 2021-10-19
### Added
- new `-autotune` runtime option, which tests and chooses the best loop unrolling strategy
- 3rd order reconstruction scheme (following Cada \& Torrilhon 2009). Can be enabled in definitions.hpp
- ppm reconstruction in Fargo. Automatically used with ORDER=3, otherwise can be enabled with Idefix_HIGH_ORDER_FARGO in cmake configuration
- new EMF averaging scheme using 2D HLLD Riemann solves
- VTK files now includes TIME, GEOMETRY and PERIODICITY fields which can be read with VTK_io python routines
- new python routines to read Idefix dump files
- new 3D Shearing box boundary conditions
- new command file to stop Idefix when running remotely
- new boundary loop wrappers in `boundaryloop.hpp`

### Changed
- code configuration with `cmake` instead of configure.py
- EMF averaging scheme is now set at run time, not compile time.
- VTK I/O python functions have been refactored: a single VTK_Read routine can now be called for all geometries
- `-restart` is ignored if no restart dump is found
- auto-detect HIP GPU offloading (used for AMD GPUs)

### Removed
- deprecated the `configure.py` script. Cmake should now be used instead (this version is the last one that still supports `configure.py`).

## [0.8.1] - 2021-06-24
### Changed
- Fixed a bug in the hydro HLL solver which used the wrong sound speed for flux computations.

## [0.8.0] - 2021-06-13
### Added
- New `DumpImage` class to load and use the data of dump files without restarting
- New Runge-Kutta-Legendre scheme to speed up parabolic term computation. Compatible with Viscosity, Ambipolar & Ohmic diffusions.

### Changed
- Optimisation: merge ExtrapolatePrimVar and Riemann solves
- Optimisation: Limit array accesses in nonIdeal MHD flux computations
- Optimisation: Improved VTK write speeds on non-cartesian geometries
- rotation now works as it should in polar & spherical coordinates (in this case, it includes both Coriolis and centrifugal acceleration)
- fix a bug in fargo which broke axisymmetric symmetry in some circumstances
- fix a bug when -restart was used without any number (use by default latest restart dump file)
- properly check dependency (uses -M option of the compiler). This generates a series of dependency files (.d) during compilation
- documentation includes on the fly doxygen generated API.

### Removed
- deprecate the `-gpu` option in `configure.py`. The GPU mode is now automatically activated if a GPU architecture is requested.
- add support for persistent options for `configure.py`, specifically for `-arch` and `-cxx`, in a user-defined `idefix.cfg` file.

## [0.7.2] - 2021-05-11
### Changed
- fixed a bug in MakeVsFromAmag which initialised a B from a user-provided vector potential with
non-zero div(B) in spherical coordinates in some circumstances

## [0.7.1] - 2021-04-26
### Changed
 - fixed a bug in the viscous flux computation in spherical coordinates (Thx F. Rincon)

## [0.7.0] - 2021-04-07
### Added
- New orbital advection scheme (aka Fargo) available in 2D and 3D HD/MHD. This implementation fixes the bug found in Pluto 4.4.
- New axis boundary condition allowing one to look at 3D problems up to the spherical axis. This option can also be used for axisymmetric problems or 3D problem with phi ranging on a fraction of 2pi.
- New 2D HLL Riemann solver for MHD evolution based on Londrillo & Del Zanna. Activated using ```#define EMF_AVERAGE  UCT_HLL```
- New python tools to read idefix debug dumps (not enabled by default) in ```pytools/idfx_io.py```
- New option to use a fixed time step during the computation. Use ```fixed_dt``` in your ini file.
- New regression tests on all of the possible EMF reconstruction schemes.
- New optional ```max_runtime``` parameter to stop the code when a given runtime is reached. This can be useful in situations where signaling is not available.

### Changed
- Improved completion logging message, including total memory used by each MPI process in each memory space (requires Kokkos>3.2), and fix performance indication overflow.
- The parameter ```first_dt``` now has a small default value, if not set in the ini file.
- EMF-related methods are now all included in the ElectroMotiveForce class.
- Refactored configure script.
- Fix a bug found in MHD+MPI which led to a slow deviation of adjacent BXs at domain boundaries. The bug fix implies an additional MPI call to synchronise EMFs at domain boundaries.
- Fix a minor bug in Hall-MHD fluxes in the 1D HLL Riemann solver
- Synchronise all of the MPI processes when a SIGUSR signal is received by one process to ensure that they all stop simultaneously.
- Fix a bug in periodic boundary conditions if only one cell is present in said direction.
- Fix an offset bug in the non-ideal EMF computation in 3D.
- Fix a bug in the python VTK Spherical reader leading to unconsistent phi coordinates when the axis is included in the simulation domain.
- Added a changelog

### Removed
- nothing
