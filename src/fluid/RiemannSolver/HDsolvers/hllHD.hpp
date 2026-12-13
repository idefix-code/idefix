// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/RiemannSolver/HDsolvers/hllHD.hpp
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

#ifndef FLUID_RIEMANNSOLVER_HDSOLVERS_HLLHD_HPP_
#define FLUID_RIEMANNSOLVER_HDSOLVERS_HLLHD_HPP_

#include "../idefix.hpp"
#include "fluid.hpp"
#include "extrapolateToFaces.hpp"
#include "flux.hpp"
#include "convertConsToPrim.hpp"

// Compute Riemann fluxes from states using HLL solver
template <typename Phys>
template<const int DIR, typename KP, Reconstruction REC>
void RiemannSolver<Phys>::HllHD(IdefixArray4D<real> &Flux) {
  idfx::pushRegion("RiemannSolver::HLL_Solver");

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
  idefix_for("HLL_Kernel",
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

      // Conservative variables
      real uL[NVAR_MAX];
      real uR[NVAR_MAX];

      // Flux (left and right)
      real fluxL[NVAR_MAX];
      real fluxR[NVAR_MAX];

      // Signal speeds
      real cL, cR, cmax;

      // 1-- Store the primitive variables on the left, right, and averaged states
      extrapol.template ExtrapolatePrimVar<REC, KP>(i, j, k, vL, vR);

      // 2-- Get the wave speed
      if constexpr(KP::haveEnergy) {
        cL = std::sqrt(eosV.GetGammaT<KP>(vL[PRS],vL[RHO])*(vL[PRS]/vL[RHO]));
        cR = std::sqrt(eosV.GetGammaT<KP>(vR[PRS],vR[RHO])*(vR[PRS]/vR[RHO]));
      } else {
        cL = HALF_F*(eosV.GetWaveSpeedT<KP>(k,j,i)
                    +eosV.GetWaveSpeedT<KP>(k-koffset,j-joffset,i-ioffset));
        cR = cL;
      }

      // 4.1
      real cminL = vL[Xn] - cL;
      real cmaxL = vL[Xn] + cL;

      real cminR = vR[Xn] - cR;
      real cmaxR = vR[Xn] + cR;

      real SL = FMIN(cminL, cminR);
      real SR = FMAX(cmaxL, cmaxR);

      cmax  = FMAX(FABS(SL), FABS(SR));

      // 2-- Compute the conservative variables: do this by extrapolation
      K_PrimToCons<Phys,KP>(uL, vL, eosV);
      K_PrimToCons<Phys,KP>(uR, vR, eosV);

      // 3-- Compute the left and right fluxes
      K_Flux<Phys,DIR,KP>(fluxL, vL, uL, cL*cL);
      K_Flux<Phys,DIR,KP>(fluxR, vR, uR, cR*cR);

      // 5-- Compute the flux from the left and right states
      if (SL > 0) {
#pragma unroll
        for (int nv = 0 ; nv < NVAR_MAX; nv++) {
          Flux(nv,k,j,i) = fluxL[nv];
        }
      } else if (SR < 0) {
#pragma unroll
        for (int nv = 0 ; nv < NVAR_MAX; nv++) {
          Flux(nv,k,j,i) = fluxR[nv];
        }
      } else {
#pragma unroll
        for(int nv = 0 ; nv < NVAR_MAX; nv++) {
          Flux(nv,k,j,i) = SL*SR*uR[nv] - SL*SR*uL[nv] + SR*fluxL[nv] - SL*fluxR[nv];
          Flux(nv,k,j,i) /= (SR - SL);
        }
      }

      //6-- Compute maximum wave speed for this sweep
      cMax(k,j,i) = cmax;
    }
  );

  idfx::popRegion();
}

#endif // FLUID_RIEMANNSOLVER_HDSOLVERS_HLLHD_HPP_
