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
#include <type_traits>
#include <utility>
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
  Reconstruction reconstruction{Reconstruction::PLM};  ///< reconstruction scheme
                                                           ///< (host-only use: the flux
                                                           ///< kernels dispatch on it via
                                                           ///< forEachReconstruction)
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
/// Only the mhd/energy bits live here: ndim and geometry are handled separately
/// (tag-dispatch helpers below for the small RHS functors; runtime elsewhere, since
/// they never index local arrays in the big kernels). ISOTHERMAL is !HAVE_ENERGY.
template <bool MHD, bool HAVE_ENERGY>
struct KernelPhysics {
  static constexpr bool mhd{MHD};
  static constexpr bool haveEnergy{HAVE_ENERGY};
  static constexpr bool isothermal{!HAVE_ENERGY};
};

/// Tag-dispatch helpers: turn the runtime Physics into compile-time tags, one axis
/// at a time, so launch sites stay flat (no nested if/switch pyramids). Each helper
/// invokes f(tag) exactly once with the tag matching the runtime value.
template <typename F>
void forEachGasPhysics(const Physics &p, F &&f) {
  if(p.dust) {
    f(KernelPhysics<false, false>{});
  } else if(p.mhd) {
    if(p.haveEnergy) f(KernelPhysics<true, true>{});
    else             f(KernelPhysics<true, false>{});
  } else {
    if(p.haveEnergy) f(KernelPhysics<false, true>{});
    else             f(KernelPhysics<false, false>{});
  }
}

template <typename F>
void forEachNDim(int ndim, F &&f) {
  switch(ndim) {
    case 1:  f(std::integral_constant<int, 1>{}); break;
    case 2:  f(std::integral_constant<int, 2>{}); break;
    default: f(std::integral_constant<int, 3>{}); break;
  }
}

template <typename F>
void forEachGeometry(Geometry g, F &&f) {
  switch(g) {
    case Geometry::Cartesian:    f(std::integral_constant<Geometry, Geometry::Cartesian>{});    break;
    case Geometry::Cylindrical:  f(std::integral_constant<Geometry, Geometry::Cylindrical>{});  break;
    case Geometry::Polar:        f(std::integral_constant<Geometry, Geometry::Polar>{});        break;
    case Geometry::Spherical:    f(std::integral_constant<Geometry, Geometry::Spherical>{});    break;
  }
}

template <typename F>
void forEachReconstruction(Reconstruction r, F &&f) {
  switch(r) {
    case Reconstruction::Constant: f(std::integral_constant<Reconstruction, Reconstruction::Constant>{}); break;
    case Reconstruction::PLM:      f(std::integral_constant<Reconstruction, Reconstruction::PLM>{});      break;
    case Reconstruction::LimO3:   f(std::integral_constant<Reconstruction, Reconstruction::LimO3>{});   break;
    case Reconstruction::PPM:      f(std::integral_constant<Reconstruction, Reconstruction::PPM>{});      break;
  }
}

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
