// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/showConfig.hpp
//
// Last modified : 08/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// - Alankar Dutta <dutta.alankar@gmail.com> (MPA Garching - 2026)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_SHOWCONFIG_HPP_
#define FLUID_SHOWCONFIG_HPP_

#include <string>

#include "idefix.hpp"
#include "fluid.hpp"
#include "dataBlock.hpp"

template<typename Phys>
void Fluid<Phys>::ShowConfig() {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::cout << Phys::prefix << ": ";
  if constexpr(Phys::radiation) {
    idfx::cout << "solving radiation equations." << std::endl;
  } else if constexpr(Phys::dust) {
    idfx::cout << "solving pressure-less dust equations." << std::endl;
  } else {
    if(physics.mhd) {
      idfx::cout << "solving MHD equations." << std::endl;
      #ifdef EVOLVE_VECTOR_POTENTIAL
        idfx::cout << Phys::prefix << ": Using EXPERIMENTAL vector potential formulation for MHD."
                  << std::endl;
      #endif
    } else {
      idfx::cout << "solving HD equations." << std::endl;
    }
  }
  // The reconstruction scheme is a runtime option ([Grid] reconstruction); keep the
  // historical banner strings so old logs stay comparable.
  idfx::cout << Phys::prefix << ": Reconstruction: ";
  switch(physics.reconstruction) {
    case Reconstruction::Constant:
      idfx::cout << "1st order (donor cell)" << std::endl;
      break;
    case Reconstruction::PLM:
      idfx::cout << "2nd order (PLM Van Leer)" << std::endl;
      break;
    case Reconstruction::LimO3:
      idfx::cout << "3rd order (LimO3)" << std::endl;
      break;
    case Reconstruction::PPM:
      idfx::cout << "4th order (PPM)" << std::endl;
      break;
  }



  if(haveRotation) {
    idfx::cout << Phys::prefix << ": Rotation ENABLED with Omega=" << this->OmegaZ << std::endl;
  }
  if(haveShearingBox) {
    idfx::cout << Phys::prefix << ": ShearingBox ENABLED with shear rate= " << this->sbS
               << " and Lx= " << sbLx << std::endl;
  }

  if(resistivityStatus.status != Disabled) {
    if(resistivityStatus.status == Constant) {
      idfx::cout << Phys::prefix << ": Ohmic resistivity ENABLED with constant resistivity eta="
                 << etaO << std::endl;
    } else if(resistivityStatus.status == UserDefFunction) {
      idfx::cout << Phys::prefix
                 << ": Ohmic resistivity ENABLED with user-defined resistivity function."
                 << std::endl;
      if(!ohmicDiffusivityFunc) {
        IDEFIX_ERROR("No user-defined Ohmic resistivity function has been enrolled.");
      }
    } else {
      IDEFIX_ERROR("Unknown Ohmic resistivity mode");
    }
    if(resistivityStatus.isExplicit) {
      idfx::cout << Phys::prefix << ": Ohmic resistivity uses an explicit time integration."
                 << std::endl;
    } else if(resistivityStatus.isRKL) {
      idfx::cout << Phys::prefix
                 << ": Ohmic resistivity uses a Runge-Kutta-Legendre time integration."
                 << std::endl;
    } else {
      IDEFIX_ERROR("Unknown time integrator for Ohmic resistivity");
    }
  }

  if(ambipolarStatus.status != Disabled) {
    if(ambipolarStatus.status == Constant) {
      idfx::cout << Phys::prefix << ": Ambipolar diffusion ENABLED with constant diffusivity xA="
                 << xA << std::endl;
    } else if(ambipolarStatus.status == UserDefFunction) {
      idfx::cout << Phys::prefix
                 << ": Ambipolar diffusion ENABLED with user-defined diffusivity function."
                 << std::endl;
      if(!ambipolarDiffusivityFunc) {
        IDEFIX_ERROR("No user-defined ambipolar diffusion function has been enrolled.");
      }
    } else {
      IDEFIX_ERROR("Unknown Ambipolar diffusion mode");
    }
    if(ambipolarStatus.isExplicit) {
      idfx::cout << Phys::prefix << ": Ambipolar diffusion uses an explicit time integration."
                 << std::endl;
    } else if(ambipolarStatus.isRKL) {
      idfx::cout << Phys::prefix
                 << ": Ambipolar diffusion uses a Runge-Kutta-Legendre time integration."
                 << std::endl;
    } else {
      IDEFIX_ERROR("Unknown time integrator for ambipolar diffusion");
    }
  }

  if(hallStatus.status != Disabled) {
    if(hallStatus.status == Constant) {
      idfx::cout << Phys::prefix << ": Hall effect ENABLED with constant diffusivity xH="
                 << xH << std::endl;
    } else if(hallStatus.status == UserDefFunction) {
      idfx::cout << Phys::prefix << ": Hall effect ENABLED with user-defined diffusivity function."
                 << std::endl;
      if(!hallDiffusivityFunc) {
        IDEFIX_ERROR("No user-defined Hall diffusivity function has been enrolled.");
      }
    } else {
      IDEFIX_ERROR("Unknown Hall effect mode");
    }
    if(hallStatus.isExplicit) {
      idfx::cout << Phys::prefix << ": Hall effect uses an explicit time integration." << std::endl;
    }  else {
      IDEFIX_ERROR("Unknown time integrator for Hall effect");
    }
  }

  if(haveTracer) {
    idfx::cout << Phys::prefix << ": " << this->nTracer << " tracers ENABLED for this fluid."
               << std::endl;
  }

  if(emfBoundaryFunc) {
    idfx::cout << Phys::prefix << ": user-defined EMF boundaries ENABLED." << std::endl;
  }
  if(userSourceTerm) {
    idfx::cout << Phys::prefix << ": user-defined source terms ENABLED." << std::endl;
  }

  if(physics.hasEos) {
    eos->ShowConfig();
  }
  rSolver->ShowConfig();

  if(physics.mhd) {
    emf->ShowConfig();
  }
  if(haveRKLParabolicTerms) {
    rkl->ShowConfig();
  }
  if(viscosityStatus.isExplicit || viscosityStatus.isRKL) {
    viscosity->ShowConfig();
  }
  if(thermalDiffusionStatus.status != Disabled) {
    thermalDiffusion->ShowConfig();
  }
  if(bragViscosityStatus.isExplicit || bragViscosityStatus.isRKL) {
    bragViscosity->ShowConfig();
  }
  if(bragThermalDiffusionStatus.status != Disabled) {
    bragThermalDiffusion->ShowConfig();
  }
  if(haveAxis) {
    boundary->axis->ShowConfig();
  }
  if(haveDrag) {
    drag->ShowConfig();
  }
  if constexpr(Phys::radiation) {
    radsource->ShowConfig();
  }
}
#endif //FLUID_SHOWCONFIG_HPP_
