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

  // Dispatch once on the host into compile-time tags (see physics.hpp): physics
  // branches are compile-time (if constexpr) inside the device kernels. The
  // reconstruction order is a separate axis (ADR 0004): it only enters the flux
  // kernels, so it is dispatched here, nested inside the physics dispatch
  // (KernelPhysics itself is deliberately not extended, since it is shared with
  // kernels that never reconstruct).
  forEachGasPhysics(physics, [&](auto kpTag) {
    using KP = std::decay_t<decltype(kpTag)>;
    forEachReconstruction(physics.reconstruction, [&](auto recTag) {
      constexpr Reconstruction REC = decltype(recTag)::value;
      if constexpr(Phys::dust) {
        switch (mySolver) {
          case HLL_DUST:
            HllDust<dir, REC>(flux);
            break;
          default: // do nothing
            IDEFIX_ERROR("Internal error: Unknown solver");
            break;
        }
      } else if constexpr(Phys::radiation) {
        switch (mySolver) {
          case HLLC_RAD: HllcRad<dir, REC>(flux); break;
          case HLL_RAD:  HllRad<dir, REC>(flux);  break;
          case LFR_RAD:  LFRRad<dir, REC>(flux);  break;
          default: // do nothing
            IDEFIX_ERROR("Internal error: Unknown solver");
            break;
        }
      } else if constexpr(KP::mhd) {
        switch (mySolver) {
          case TVDLF_MHD: TvdlfMHD<dir, KP, REC>(flux); break;
          case HLL_MHD:   HllMHD<dir, KP, REC>(flux);   break;
          case HLLD_MHD:  HlldMHD<dir, KP, REC>(flux);  break;
          case ROE_MHD:   RoeMHD<dir, KP, REC>(flux);   break;
          default: break;
        }
      } else {
        // Default hydro solvers
        switch (mySolver) {
          case TVDLF: TvdlfHD<dir, KP, REC>(flux); break;
          case HLL:   HllHD<dir, KP, REC>(flux);   break;
          case HLLC:  HllcHD<dir, KP, REC>(flux);  break;
          case ROE:   RoeHD<dir, KP, REC>(flux);   break;
          default: // do nothing
            IDEFIX_ERROR("Internal error: Unknown solver");
            break;
        }
      }
    });
  });
  idfx::popRegion();
}
#endif // FLUID_RIEMANNSOLVER_CALCFLUX_HPP_
