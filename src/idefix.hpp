// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/idefix.hpp
//
// Last modified : 10/2024
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2020 - 2024)
// - Soufiane Baghdadi <soufiane.baghdadi@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021)
// - Clément Robert <clement.robert@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2024)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef IDEFIX_HPP_
#define IDEFIX_HPP_
#include <fstream>
#include <iostream>
#include <cstdio>
#include <Kokkos_Core.hpp>
// #include <Kokkos_DualView.hpp> // do we still need this?
#ifdef WITH_MPI
#include <mpi.h>
#endif

using Device = Kokkos::DefaultExecutionSpace;
using Layout = Kokkos::LayoutRight;

/// Type of loops we admit in idefix (see loop.hpp for details)
enum class LoopPattern { SIMDFOR, RANGE, MDRANGE, TPX, TPTTRTVR, UNDEFINED };

#define     YES     255
#define     NO      0

#define     SMALL_NUMBER      (1e-10)

/* ---- Geometry (runtime, parsed from [Grid] geometry in the input file) ----  */

/// Coordinate system of the grid. The integer values match the historical
/// GEOMETRY macro so that quantities stored as integers (e.g. in dumps)
/// keep the same encoding.
enum class Geometry : int { Cartesian = 1, Cylindrical = 2, Polar = 3, Spherical = 4 };

/// Reconstruction scheme of the primitive variables, selected at runtime from
/// [Grid] reconstruction. The integer values match the historical ORDER macro so that
/// quantities stored as integers (e.g. the reconstruction field in dumps) keep the
/// same encoding.
enum class Reconstruction : int { Constant = 1, PLM = 2, LimO3 = 3, PPM = 4 };

#define     IDIR    0
#define     JDIR    1
#define     KDIR    2


// Basic configuration
#ifndef DEFINITIONS_FILE
  #include "definitions.hpp"
#else
  #include DEFINITIONS_FILE
#endif
#include "real_types.hpp"

#ifdef EMF_AVERAGE
#error EMF_AVERAGE is deprecated. Use hydro/emf in the input file to set the emf averaging scheme
#endif
// Geometry is a runtime option ([Grid] geometry); the legacy GEOMETRY macro is gone.
#ifdef GEOMETRY
#error "The GEOMETRY macro has been removed: set [Grid] geometry in the input file instead"
#endif
// The reconstruction order is a runtime option ([Grid] reconstruction); the legacy
// ORDER macro is gone.
#ifdef ORDER
#error "The ORDER macro has been removed: set [Grid] reconstruction in the input file instead"
#endif


// Field slots: fixed layout, independent of the runtime configuration.
// All slots are always allocated in memory; the runtime Physics::nvar
// says how many of them are active.
// The number of vector components (velocity, magnetic field) is fixed to 3.
constexpr int RHO = 0;
constexpr int MX1 = 1;
constexpr int MX2 = 2;
constexpr int MX3 = 3;
constexpr int ENG = 4;
constexpr int BX1 = 5;
constexpr int BX2 = 6;
constexpr int BX3 = 7;
constexpr int PRS = ENG;

constexpr int VX1 = MX1;
constexpr int VX2 = MX2;
constexpr int VX3 = MX3;

// Maximum number of field slots (fixed layout): RHO, MX1..3, ENG, BX1..3
constexpr int NVAR_MAX = 8;

// Face-centered variables
constexpr int BX1s = 0;
constexpr int BX2s = 1;
constexpr int BX3s = 2;

// Edge-centered variables
#ifdef EVOLVE_VECTOR_POTENTIAL
  constexpr int AX1e = 0;
  constexpr int AX2e = 1;
  constexpr int AX3e = 2;
#endif

//Shortcuts for radiation field
constexpr int ER = 0;
constexpr int FR1 = 1;
constexpr int FR2 = 2;
constexpr int FR3 = 3;

// User-friendly component aliases in non-cartesian geometries.
// The radial component is always X1; the mapping of the second and third
// components to (theta/phi, phi/z) depends on the runtime geometry:
//   cylindrical: X2=z,  X3=phi ; polar: X2=phi, X3=z ; spherical: X2=th, X3=phi
KOKKOS_INLINE_FUNCTION int iVR(Geometry) { return VX1; }
KOKKOS_INLINE_FUNCTION int iMR(Geometry) { return MX1; }
KOKKOS_INLINE_FUNCTION int iBR(Geometry) { return BX1; }
KOKKOS_INLINE_FUNCTION int iFR(Geometry) { return FR1; }
KOKKOS_INLINE_FUNCTION int iVZ(Geometry g) { return (g == Geometry::Cylindrical) ? VX2 : VX3; }
KOKKOS_INLINE_FUNCTION int iMZ(Geometry g) { return (g == Geometry::Cylindrical) ? MX2 : MX3; }
KOKKOS_INLINE_FUNCTION int iBZ(Geometry g) { return (g == Geometry::Cylindrical) ? BX2 : BX3; }
KOKKOS_INLINE_FUNCTION int iFZ(Geometry g) { return (g == Geometry::Cylindrical) ? FR2 : FR3; }
KOKKOS_INLINE_FUNCTION int iVPHI(Geometry g) { return (g == Geometry::Polar) ? VX2 : VX3; }
KOKKOS_INLINE_FUNCTION int iMPHI(Geometry g) { return (g == Geometry::Polar) ? MX2 : MX3; }
KOKKOS_INLINE_FUNCTION int iBPHI(Geometry g) { return (g == Geometry::Polar) ? BX2 : BX3; }
KOKKOS_INLINE_FUNCTION int iFPHI(Geometry g) { return (g == Geometry::Polar) ? FR2 : FR3; }
KOKKOS_INLINE_FUNCTION int iVTH(Geometry) { return VX2; }
KOKKOS_INLINE_FUNCTION int iMTH(Geometry) { return MX2; }
KOKKOS_INLINE_FUNCTION int iBTH(Geometry) { return BX2; }
KOKKOS_INLINE_FUNCTION int iFTH(Geometry) { return FR2; }

// Direction interface-count offsets (former IOFFSET/JOFFSET/KOFFSET macros)
// are now the runtime function dirOffset(dir, ndim) in macros.hpp.


// File handler depends on the type of I/O we use
#ifdef WITH_MPI
using IdfxFileHandler = MPI_File;
#else
using IdfxFileHandler = FILE*;
#endif

// Types of boundary which can be treated
enum BoundaryType { internal, periodic, reflective, outflow,shearingbox,
                    axis, userdef, undefined};
enum BoundarySide { left, right};
enum class SliceType {Cut, Average};

// Type of grid coarsening
enum GridCoarsening{disabled,
                    enabled,
                    dynamic}; ///< enabled = static coarsening (static is a reserved c++ keyword)

// Commonly used classes and functions
#include "global.hpp"
#include "error.hpp"
#include "macros.hpp"
#include "loop.hpp"
#include "reduce.hpp"
#include "arrays.hpp"

#endif  //  IDEFIX_HPP_
