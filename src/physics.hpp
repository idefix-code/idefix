// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/physics.hpp
//
// Last modified : 11/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef PHYSICS_HPP_
#define PHYSICS_HPP_

#include <string>
#include "idefix.hpp"

class Input;

/// Type of equation of state, selected at runtime from the input file
enum class EosType { Adiabatic, Isothermal, Custom };

/// Runtime physics configuration.
/// This is a POD on purpose: it is passed by value into Kokkos kernels
/// (bitwise-copied into the functor), so it must stay trivially copyable
/// and must not contain std::string or other host-only types.
struct Physics {
  bool mhd{false};         ///< magnetic field is evolved (constrained transport)
  bool haveEnergy{true};   ///< the energy equation is evolved
  bool isothermal{false};  ///< isothermal EOS (implies haveEnergy == false)
  bool hasEos{true};       ///< an equation-of-state object is required (false for dust)
  EosType eos{EosType::Adiabatic};  ///< selected equation of state
  bool dust{false};        ///< this fluid is a dust species (not the gas)
  bool radiation{false};   ///< this fluid is a radiation frequency group
  int nvar{5};             ///< active field count, excluding tracers
  int nSlots{8};           ///< allocated field slots (fixed layout, always allocated)
  int ndim{3};             ///< active grid dimensions (1, 2 or 3)
  Geometry geometry{Geometry::Cartesian};  ///< coordinate system of the grid
};

/// Parse the runtime physics configuration from the input file
/// ([Hydro] mhd and [Hydro] eos entries). Defined in physics.cpp.
Physics ParsePhysics(Input &input);

/// Compile-time mirror of the runtime Physics flags.
/// Hot device kernels (Riemann solvers, flux helpers, RHS functors) are templated
/// on this type so that physics branches are resolved at compile time (if constexpr)
/// instead of generating dual-path kernels (see ADR 0003: template dispatch is
/// reserved for profiled hotspots). The runtime Physics object is dispatched once
/// on the host into one of these instantiations per kernel launch.
template <bool MHD, bool HAVE_ENERGY, bool ISOTHERMAL>
struct KernelPhysics {
  static constexpr bool mhd{MHD};
  static constexpr bool haveEnergy{HAVE_ENERGY};
  static constexpr bool isothermal{ISOTHERMAL};
};

// Physics traits: only the compile-time gas/dust distinction remains here.
// Everything else (mhd, energy, eos, nvar) is runtime (see struct Physics above).
struct DefaultPhysics {
  static constexpr bool dust{false};
  static constexpr bool radiation{false};
  static constexpr std::string_view prefix = "Hydro";
};

// Some Dust
struct DustPhysics {
  static constexpr bool dust{true};
  static constexpr bool radiation{false};  // No radiation for dust for now
  static constexpr std::string_view prefix = "Dust";
};

// Radiation Physics
struct RadiationPhysics {
  static constexpr bool dust{false};
  static constexpr bool radiation{true};
  // Active field count of a radiation fluid: ER, FR1..FR3 (fixed layout, the
  // runtime Physics::nvar is set to the same value in the Fluid constructor)
  static constexpr int nvar{1+3};
  static constexpr std::string_view prefix = "Rad";
};

#endif // PHYSICS_HPP_
