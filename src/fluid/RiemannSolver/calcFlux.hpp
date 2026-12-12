// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/RiemannSolver/calcFlux.hpp
//
// Last modified : 10/2023
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_RIEMANNSOLVER_CALCFLUX_HPP_
#define FLUID_RIEMANNSOLVER_CALCFLUX_HPP_

#include "hlldMHD.hpp"
#include "hllMHD.hpp"
#include "roeMHD.hpp"
#include "tvdlfMHD.hpp"

#include "hllcHD.hpp"
#include "hllHD.hpp"
#include "tvdlfHD.hpp"
#include "roeHD.hpp"
#include "hllDust.hpp"
#include "hllcRad.hpp"
#include "hllRad.hpp"
#include "lfrRad.hpp"

#include "shockFlattening.hpp"

// Compute Riemann fluxes from states
template <typename Phys>
template <int dir>
void RiemannSolver<Phys>::CalcFlux(IdefixArray4D<real> &flux) {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::pushRegion("RiemannSolver::CalcFlux");
  if constexpr(dir == IDIR) {
    // enable shock flattening
    if(haveShockFlattening) {
      shockFlattening->FindShock();
      //printf("Have shock flattening for radiation= %s\n",Phys::radiation ? "true" : "false");
    }
  }

  // Dispatch once on the host: the kernels are templated on KernelPhysics so that
  // physics branches are compile-time (if constexpr) inside the device kernels.
  if(physics.mhd) {
    if(physics.haveEnergy) {
      switch (mySolver) {
        case TVDLF_MHD:
          TvdlfMHD<dir, KernelPhysics<true,true,false>>(flux);
          break;
        case HLL_MHD:
          HllMHD<dir, KernelPhysics<true,true,false>>(flux);
          break;
        case HLLD_MHD:
          HlldMHD<dir, KernelPhysics<true,true,false>>(flux);
          break;
        case ROE_MHD:
          RoeMHD<dir, KernelPhysics<true,true,false>>(flux);
          break;
        default:
          break;
      }
    } else if constexpr(Phys::radiation) {
      switch (mySolver) {
        case HLLC_RAD:
          HllcRad<dir>(flux);
          break;
        case HLL_RAD:
          HllRad<dir>(flux);
          break;
        case LFR_RAD:
          LFRRad<dir>(flux);
          break;
        default: // do nothing
          IDEFIX_ERROR("Internal error: Unknown solver");
          break;
      }
    } else {
      switch (mySolver) {
        case TVDLF_MHD:
          TvdlfMHD<dir, KernelPhysics<true,false,true>>(flux);
          break;
        case HLL_MHD:
          HllMHD<dir, KernelPhysics<true,false,true>>(flux);
          break;
        case HLLD_MHD:
          HlldMHD<dir, KernelPhysics<true,false,true>>(flux);
          break;
        case ROE_MHD:
          RoeMHD<dir, KernelPhysics<true,false,true>>(flux);
          break;
        default:
          break;
      }
    }
  } else {
    if constexpr(Phys::dust) {
      switch (mySolver) {
        case HLL_DUST:
          HllDust<dir>(flux);
          break;
        default: // do nothing
          IDEFIX_ERROR("Internal error: Unknown solver");
          break;
      }
    } else {
      // Default hydro solvers
      if(physics.haveEnergy) {
        switch (mySolver) {
          case TVDLF:
            TvdlfHD<dir, KernelPhysics<false,true,false>>(flux);
            break;
          case HLL:
            HllHD<dir, KernelPhysics<false,true,false>>(flux);
            break;
          case HLLC:
            HllcHD<dir, KernelPhysics<false,true,false>>(flux);
            break;
          case ROE:
            RoeHD<dir, KernelPhysics<false,true,false>>(flux);
            break;
          default: // do nothing
            IDEFIX_ERROR("Internal error: Unknown solver");
            break;
        }
      } else {
        switch (mySolver) {
          case TVDLF:
            TvdlfHD<dir, KernelPhysics<false,false,true>>(flux);
            break;
          case HLL:
            HllHD<dir, KernelPhysics<false,false,true>>(flux);
            break;
          case HLLC:
            HllcHD<dir, KernelPhysics<false,false,true>>(flux);
            break;
          case ROE:
            RoeHD<dir, KernelPhysics<false,false,true>>(flux);
            break;
          default: // do nothing
            IDEFIX_ERROR("Internal error: Unknown solver");
            break;
        }
      }
    }// Dust
  }
  idfx::popRegion();
}
#endif // FLUID_RIEMANNSOLVER_CALCFLUX_HPP_
