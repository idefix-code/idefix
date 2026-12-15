// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/braginskii/bragViscosity.cpp
//
// Last modified : 01/2025
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// - Jean Kempf <jean.kempf@irap.omp.eu> (IRAP - 2025)
// - Victor Réville <vreville@irap.omp.eu> (IRAP - 2025)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

// This source code is largely inspired from the viscous_flux of Pluto4.2
// ((c) P. Tzeferacos & A. Mignone)

// Implementation of monotonicity-preserving viscous flux following ZuHone et al.,
// ApJ

#include <string>

#include "idefix.hpp"
#include "bragViscosity.hpp"
#include "dataBlock.hpp"
#include "fluid.hpp"



void BragViscosity::InitArrays() {
  // Allocate and fill arrays when needed
  const Geometry geometry = data->physics.geometry;
  if(geometry != Geometry::Cartesian) {
    one_dmu = IdefixArray1D<real>("BragViscosity_1dmu", data->np_tot[JDIR]);
    IdefixArray1D<real> dmu = one_dmu;
    IdefixArray1D<real> th = data->x[JDIR];
    idefix_for("ViscousInitGeometry",1,data->np_tot[JDIR],
      KOKKOS_LAMBDA(int j) {
        // ONE_F/COS/SIN keep the expression in `real`: with double literals, fabsf would
        // be given a double argument and icpx -Wabsolute-value (with -Werror) fails
        real scrch =  FABS((ONE_F-COS(th(j)))*(SIN(th(j)) >= 0.0 ? ONE_F:-ONE_F)
                     -(ONE_F-COS(th(j-1))) * (SIN(th(j-1)) > 0.0 ? ONE_F:-ONE_F));
        dmu(j) = 1.0/scrch;
      });
  }
  bragViscSrc = IdefixArray4D<real>("BragViscosity_source", 3, data->np_tot[KDIR],
                                                                data->np_tot[JDIR],
                                                                data->np_tot[IDIR]);
}
void BragViscosity::ShowConfig() {
  const Geometry geometry = data->physics.geometry;
  if(status.status==Constant) {
    idfx::cout << "Braginskii Viscosity: ENABLED with constant braginskii viscosity etaBrag="
                    << this->etaBrag << " ."<< std::endl;
  } else if (status.status==UserDefFunction) {
    idfx::cout << "Braginskii Viscosity: ENABLED with user-defined braginskii viscosity function."
                   << std::endl;
    if(!bragViscousDiffusivityFunc) {
      IDEFIX_ERROR("No braginskii viscosity function has been enrolled");
    }
  } else {
    IDEFIX_ERROR("Unknown braginskii viscosity mode");
  }
  if(this->status.isExplicit) {
    idfx::cout << "Braginskii Viscosity: uses an explicit time integration." << std::endl;
  } else if(this->status.isRKL) {
    idfx::cout << "Braginskii Viscosity: uses a Runge-Kutta-Legendre time integration."
                << std::endl;
  } else {
    IDEFIX_ERROR("Unknown time integrator for braginskii viscosity.");
  }
  if(haveSlopeLimiter) {
    if(haveMonotizedCentral) {
      idfx::cout << "Braginskii Viscosity: uses the "
      "monotonized central slope limiter." << std::endl;
    } else if(haveVanLeer) {
      idfx::cout << "Braginskii Viscosity: uses the van Leer slope limiter." << std::endl;
    } else {
      IDEFIX_ERROR("Unknown slope limiter for braginskii viscosity.");
    }
  }

  if(geometry == Geometry::Cylindrical || geometry == Geometry::Polar) {
    IDEFIX_WARNING("Braginskii viscosity in cylindrical and polar coordinates "
                   "has been implemented but never tested so far.");
  }
}

void BragViscosity::EnrollBragViscousDiffusivity(DiffusivityFunc myFunc) {
  if(this->status.status != UserDefFunction) {
    IDEFIX_WARNING("Braginskii viscous diffusivity enrollment requires Hydro/BragViscosity "
                 "to be set to userdef in .ini file");
  }
  this->bragViscousDiffusivityFunc = myFunc;
}

// This function computes the viscous flux and stores it in hydro->fluxRiemann
// (this avoids an extra array)
// Associated source terms, present in non-cartesian geometry are also computed
// and stored in this->viscSrc for later use (in calcRhs).
void BragViscosity::AddBragViscousFlux(int dir, const real t, const IdefixArray4D<real> &Flux) {
  idfx::pushRegion("BragViscosity::AddBragViscousFlux");
  switch(limiter) {
    case PLMLimiter::VanLeer:
      this->AddBragViscousFluxLim<PLMLimiter::VanLeer>(dir,t,Flux);
      break;
    case PLMLimiter::McLim:
      this->AddBragViscousFluxLim<PLMLimiter::McLim>(dir,t,Flux);
      break;
    case PLMLimiter::MinMod:
      this->AddBragViscousFluxLim<PLMLimiter::MinMod>(dir,t,Flux);
      break;
    default:
      IDEFIX_ERROR("The slope limiter for the Braginskii viscosity is not defined.");
      break;
  }
  idfx::popRegion();
}
