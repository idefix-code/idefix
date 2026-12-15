// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/eos/eos.hpp
//
// Last modified : 11/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2022-2026)
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_EOS_EOS_HPP_
#define FLUID_EOS_EOS_HPP_

// When a custom EOS file is provided at compile time (-DIdefix_CUSTOM_EOS_FILE=...),
// it defines the EquationOfState class itself and forces EosType::Custom.
#ifdef EOS_FILE
  #include EOS_FILE
#else

#include <string>
#include "idefix.hpp"
#include "input.hpp"
#include "physics.hpp"
#include "fluid_defs.hpp"
#include "dataBlock.hpp"

// Tagged-POD equation of state. The EOS type is a *runtime* parameter
// (Physics::eos, set from [Hydro] eos in the input file), so the device methods
// switch on the tag. There is deliberately no virtual dispatch: this class is
// called inside Kokkos kernels and bitwise-copied into the functors.
class EquationOfState {
 public:
  EquationOfState() = default;

  EquationOfState(Input &input, DataBlock *data, std::string prefix, EosType type) {
    this->type = type;
    if(type == EosType::Adiabatic) {
      this->gamma = input.GetOrSet<real>(prefix,"gamma",0, 5.0/3.0);
      this->mu = input.GetOrSet<real>(prefix,"mu",0, 1.);
    } else if(type == EosType::Isothermal) {
      std::string isoString = input.Get<std::string>(prefix,"csiso",0);
      if(isoString.compare("constant") == 0) {
        this->haveIsoSoundSpeed = Constant;
        this->isoSoundSpeed = input.Get<real>(prefix,"csiso",1);
      } else if(isoString.compare("userdef") == 0) {
        this->haveIsoSoundSpeed = UserDefFunction;
        this->isoSoundSpeedArray = IdefixArray3D<real>(prefix+"_csIso",
                                    data->np_tot[KDIR], data->np_tot[JDIR], data->np_tot[IDIR]);
      } else {
        IDEFIX_ERROR("csiso admits only constant or userdef entries");
      }
    } else {
      IDEFIX_ERROR("EquationOfState: unknown EOS type (internal error)");
    }
  }

  void ShowConfig() {
    if(type == EosType::Adiabatic) {
      idfx::cout << "EquationOfState: adiabatic (ideal gas) with gamma=" << this->gamma
                 << " and mu=" << this->mu << std::endl;
    } else if(type == EosType::Isothermal) {
      if(haveIsoSoundSpeed == Constant) {
        idfx::cout << "EquationOfState: isothermal with cs=" << isoSoundSpeed << "."
                   << std::endl;
      } else if(haveIsoSoundSpeed == UserDefFunction) {
        idfx::cout << "EquationOfState: isothermal with user-defined cs function."
                   << std::endl;
        if(!isoSoundSpeedFunc) {
          IDEFIX_ERROR("No user-defined isothermal sound speed function has been enrolled.");
        }
      }
    }
  }

  // First adiabatic exponent. In the ideal and isothermal EOS, gamma does not depend
  // on the gas state, so we add default values to 0 here so that GetGamma can be called
  // without any argument
  KOKKOS_INLINE_FUNCTION real GetGamma(real P = 0.0, real rho = 0.0) const {
    if(type == EosType::Isothermal) return 1.0;
    return gamma;
  }

  // Mean molecular weight (used by the radiation source terms to convert
  // pressure/density into a temperature). In the isothermal EOS, mu is unused.
  KOKKOS_INLINE_FUNCTION real GetMu(real P = 0.0, real rho = 0.0) const {
    if(type == EosType::Isothermal) return 1.0;
    return mu;
  }

  // Compile-time-EOS variants for hot kernels templated on KernelPhysics: the tag
  // branch is resolved at compile time (if constexpr), so no runtime branch and no
  // dead Kokkos::abort code remain in the kernel.
  template<typename KP>
  KOKKOS_INLINE_FUNCTION real GetGammaT(real P = 0.0, real rho = 0.0) const {
    if constexpr(KP::isothermal) { return 1.0; } else { return gamma; }
  }

  // Refresh the eos (recompute coefficients and tables)
  void Refresh(DataBlock &data, real t) {
    idfx::pushRegion("EquationOfState::Refresh");
    if(type == EosType::Isothermal && haveIsoSoundSpeed == UserDefFunction) {
      if(isoSoundSpeedFunc) {
        idfx::pushRegion("EquationOfState::UserDefSoundSpeed");
        isoSoundSpeedFunc(data, t, isoSoundSpeedArray);
        idfx::popRegion();
      } else {
        IDEFIX_ERROR("No user-defined isothermal sound speed function has been enrolled");
      }
    }
    idfx::popRegion();
  }

  // Wave speed (only defined for the isothermal EOS)
  KOKKOS_INLINE_FUNCTION real GetWaveSpeed(const int k, const int j, const int i) const {
    if(type == EosType::Isothermal) {
      if(haveIsoSoundSpeed == UserDefFunction) {
        return isoSoundSpeedArray(k,j,i);
      } else {
        return isoSoundSpeed;
      }
    }
    Kokkos::abort("GetWaveSpeed should be used only for isothermal EOS");
    return 0;
  }

  // Internal energy from pressure and density (not defined for isothermal EOS)
  KOKKOS_INLINE_FUNCTION real GetInternalEnergy(real P, real rho) const {
    if(type == EosType::Isothermal) {
      Kokkos::abort("Internal energy is not defined in the isothermal EOS");
      return 0;
    }
    return P/(gamma-1.0);
  }

  // Pressure from internal energy and density (not defined for isothermal EOS)
  KOKKOS_INLINE_FUNCTION real GetPressure(real Eint, real rho) const {
    if(type == EosType::Isothermal) {
      Kokkos::abort("Pressure is not defined in the isothermal EOS");
      return 0;
    }
    return Eint * (gamma-1.0);
  }

  // Compile-time-EOS variants (see GetGammaT)
  template<typename KP>
  KOKKOS_INLINE_FUNCTION real GetInternalEnergyT(real P, real rho) const {
    if constexpr(KP::isothermal) {
      Kokkos::abort("Internal energy is not defined in the isothermal EOS");
      return 0;
    } else {
      return P/(gamma-1.0);
    }
  }

  template<typename KP>
  KOKKOS_INLINE_FUNCTION real GetPressureT(real Eint, real rho) const {
    if constexpr(KP::isothermal) {
      Kokkos::abort("Pressure is not defined in the isothermal EOS");
      return 0;
    } else {
      return Eint * (gamma-1.0);
    }
  }

  template<typename KP>
  KOKKOS_INLINE_FUNCTION real GetWaveSpeedT(const int k, const int j, const int i) const {
    if constexpr(KP::isothermal) {
      if(haveIsoSoundSpeed == UserDefFunction) {
        return isoSoundSpeedArray(k,j,i);
      } else {
        return isoSoundSpeed;
      }
    } else {
      Kokkos::abort("GetWaveSpeed should be used only for isothermal EOS");
      return 0;
    }
  }

  // Enroll user-defined isothermal sound speed
  void EnrollIsoSoundSpeed(IsoSoundSpeedFunc func) {
    if(type != EosType::Isothermal || this->haveIsoSoundSpeed != UserDefFunction) {
      IDEFIX_WARNING("Isothermal sound speed enrollment requires eos=isothermal and "
                     "Hydro/csiso to be set to userdef in .ini file");
    }
    this->isoSoundSpeedFunc = func;
  }

 private:
  EosType type{EosType::Adiabatic};
  real gamma = 5.0/3.0;   // copy-init: brace-init would narrow double->real (float), which
                         // clang/icpx reject with -Wc++11-narrowing in single precision
  real mu{1.0};
  real isoSoundSpeed{0};
  HydroModuleStatus haveIsoSoundSpeed{Disabled};
  IdefixArray3D<real> isoSoundSpeedArray;
  IsoSoundSpeedFunc isoSoundSpeedFunc{NULL};
};

#endif // EOS_FILE

#endif // FLUID_EOS_EOS_HPP_
