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

/* ---- Geometry Labels ( > 0) ----  */

#define CARTESIAN    1
#define CYLINDRICAL  2
#define POLAR        3
#define SPHERICAL    4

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
#if GEOMETRY == CYLINDRICAL && DIMENSIONS == 3
  #error CYLINDRICAL should only be used with DIMENSIONS <= 2. Use POLAR for 3D problems.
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
  #if DIMENSIONS < 3
    #define AX1e   250
    #define AX2e   251
    #define AX3e   0
  #else
    #define AX1e   0
    #define AX2e   1
    #define AX3e   2
  #endif
#endif

//Shortcuts for radiation field
#define ER 0
#define FR1 1
#define FR2 2
#define FR3 3

// User-Friendly variables in non-cartesian geometry
#if GEOMETRY == CYLINDRICAL
  #define iVR    VX1
  #define iMR    MX1
  #define iBR    BX1
  #define iFR    FR1
  #define iVZ    VX2
  #define iMZ    MX2
  #define iBZ    BX2
  #define iFZ    FR2
  #define iVPHI  VX3
  #define iMPHI  MX3
  #define iBPHI  BX3
  #define iFPHI  FR3
#endif

#if GEOMETRY == POLAR
  #define iVR    VX1
  #define iMR    MX1
  #define iBR    BX1
  #define iFR    FR1
  #define iVPHI  VX2
  #define iMPHI  MX2
  #define iBPHI  BX2
  #define iFPHI  FR2
  #define iVZ    VX3
  #define iMZ    MX3
  #define iBZ    BX3
  #define iFZ    FR3
#endif

#if GEOMETRY == SPHERICAL
  #define iVR    VX1
  #define iMR    MX1
  #define iBR    BX1
  #define iFR    FR1
  #define iVTH   VX2
  #define iMTH   MX2
  #define iBTH   BX2
  #define iFTH   FR2
  #define iVPHI  VX3
  #define iMPHI  MX3
  #define iBPHI  BX3
  #define iFPHI  FR3
#endif

// Some macro definitions


#if DIMENSIONS == 1
    #define     IOFFSET     1
    #define     JOFFSET     0
    #define     KOFFSET     0
#endif
#if DIMENSIONS == 2
    #define     IOFFSET     1
    #define     JOFFSET     1
    #define     KOFFSET     0
#endif
#if DIMENSIONS == 3
    #define     IOFFSET     1
    #define     JOFFSET     1
    #define     KOFFSET     1
#endif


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
