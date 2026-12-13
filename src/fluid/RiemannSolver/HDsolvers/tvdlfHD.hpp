// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/RiemannSolver/HDsolvers/tvdlfHD.hpp
//
// Last modified : 10/2023
//
// Copyright(C) by :
// - Soufiane Baghdadi <soufiane.baghdadi@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2020)
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2020 - 2023)
// - Clément Robert <clement.robert@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_RIEMANNSOLVER_HDSOLVERS_TVDLFHD_HPP_
#define FLUID_RIEMANNSOLVER_HDSOLVERS_TVDLFHD_HPP_

#include "../idefix.hpp"
#include "fluid.hpp"
#include "extrapolateToFaces.hpp"
#include "flux.hpp"
#include "convertConsToPrim.hpp"

// Compute Riemann fluxes from states using TVDLF solver
template <typename Phys>
template<const int DIR, typename KP, Reconstruction REC>
void RiemannSolver<Phys>::TvdlfHD(IdefixArray4D<real> &Flux) {
  idfx::pushRegion("RiemannSolver::TVDLF_Solver");

  constexpr int ioffset = (DIR==IDIR) ? 1 : 0;
  constexpr int joffset = (DIR==JDIR) ? 1 : 0;
  constexpr int koffset = (DIR==KDIR) ? 1 : 0;

  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Vs = this->Vs;
  IdefixArray3D<real> cMax = this->cMax;
  EquationOfState eos = *(hydro->eos.get());

  // Required for high order interpolations
  IdefixArray1D<real> dx = this->data->dx[DIR];

  ExtrapolateToFaces<Phys,DIR> extrapol = *this->GetExtrapolator<DIR>();

  idefix_for("TVDLF_Kernel",
             data->beg[KDIR],data->end[KDIR]+koffset,
             data->beg[JDIR],data->end[JDIR]+joffset,
             data->beg[IDIR],data->end[IDIR]+ioffset,
    KOKKOS_LAMBDA (int k, int j, int i) {
      // Hoisted capture: NVCC extended lambdas cannot first-capture a variable
      // inside a constexpr-if branch; eosP is used unconditionally here.
      [[maybe_unused]] const EquationOfState eosV = eos;
      // Unconditional use: NVCC extended lambdas cannot first-capture a variable
      // inside a constexpr-if branch (the offsets are used there for GetWaveSpeed)
      [[maybe_unused]] const int offsetsDummy = ioffset + joffset + koffset;
      // Init the directions (should be in the kernel for proper optimisation by the compilers)
      constexpr int Xn = DIR+MX1;

      // Primitive variables
      real vL[NVAR_MAX];
      real vR[NVAR_MAX];
      real vRL[NVAR_MAX];

      // Conservative variables
      real uL[NVAR_MAX];
      real uR[NVAR_MAX];

      // Flux (left and right)
      real fluxL[NVAR_MAX];
      real fluxR[NVAR_MAX];

      // Signal speeds
      real cRL, cmax;

      // 1-- Read primitive variables
      extrapol.template ExtrapolatePrimVar<REC, KP>(i, j, k, vL, vR);

#pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX; nv++) {
        vRL[nv] = HALF_F*(vL[nv]+vR[nv]);
      }

      // 2-- Get the wave speed
if constexpr(KP::haveEnergy) {
      cRL = std::sqrt(eosV.GetGammaT<KP>(vRL[PRS],vRL[RHO])*(vRL[PRS]/vRL[RHO]));
} else {
      cRL = HALF_F*(eosV.GetWaveSpeedT<KP>(k,j,i)
                   +eosV.GetWaveSpeedT<KP>(k-koffset,j-joffset,i-ioffset));
}
      cmax = FMAX(FABS(vRL[Xn]+cRL),FABS(vRL[Xn]-cRL));


      // 3-- Compute the conservative variables
      K_PrimToCons<Phys,KP>(uL, vL, eosV);
      K_PrimToCons<Phys,KP>(uR, vR, eosV);

      // 4-- Compute the left and right fluxes
      K_Flux<Phys,DIR,KP>(fluxL, vL, uL, cRL*cRL);
      K_Flux<Phys,DIR,KP>(fluxR, vR, uR, cRL*cRL);

      // 5-- Compute the flux from the left and right states
#pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX; nv++) {
        Flux(nv,k,j,i) = HALF_F*(fluxL[nv]+fluxR[nv] - cmax*(uR[nv]-uL[nv]));
      }

      //6-- Compute maximum wave speed for this sweep
      cMax(k,j,i) = cmax;
    }
  );

  idfx::popRegion();
}

#endif // FLUID_RIEMANNSOLVER_HDSOLVERS_TVDLFHD_HPP_
