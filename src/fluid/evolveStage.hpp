// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/evolveStage.hpp
//
// Last modified : 02/2025
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023 - 2025)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_EVOLVESTAGE_HPP_
#define FLUID_EVOLVESTAGE_HPP_

#include "fluid.hpp"
#include "riemannSolver.hpp"
#include "forcing.hpp"

template<typename Phys>
template<int dir>
void Fluid<Phys>::LoopDir(const real t, const real dt) {
    [[maybe_unused]] const Physics &physics = this->physics;
    // Step 2: compute the intercell flux with our Riemann solver, store the resulting InvDt
    this->rSolver->template CalcFlux<dir>(this->FluxRiemann[dir]);

    // Step 2.5: compute intercell parabolic flux when needed
    if(haveExplicitParabolicTerms) CalcParabolicFlux<dir>(t);

    // If we have tracers, compute the tracer intercell flux
    if(haveTracer) {
      this->tracer->template CalcFlux<dir, Phys>(this->FluxRiemann[dir]);
    }

    // Step 3: compute the resulting evolution of the conserved variables, stored in Uc
    CalcRightHandSide<dir>(t,dt);
    if(haveTracer) {
      this->tracer->template CalcRightHandSide<dir, Phys>(this->FluxRiemann[dir],t ,dt);
    }

    // Recursive: do next dimension (constexpr cap to stop template recursion at dir==2)
    if constexpr (dir+1 < 3) {
      if(dir+1 < physics.ndim) LoopDir<dir+1>(t, dt);
    }
}



// Evolve one step forward in time of hydro
template<typename Phys>
void Fluid<Phys>::EvolveStage(const real t, const real dt) {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::pushRegion("Fluid_"+prefix+"::EvolveStage");
  // Compute current when needed
  if(needExplicitCurrent) CalcCurrent();

  if(hallStatus.status == UserDefFunction) {
    if(hallDiffusivityFunc)
      hallDiffusivityFunc(*data, t, xHall);
    else
      IDEFIX_ERROR("No user-defined Hall diffusivity function has been enrolled");
  }

  if(physics.hasEos) {
    eos->Refresh(*data, t);
  }

  // Compute userfunc opacities
  if(physics.radiation) {
    if (haveUserfuncKappa) {
      kappaFunc(*data,kappapArr,kapparArr);
    }
    if (haveUserfuncXi) {
      xiFunc(*data,xiArr);
    }
    if (haveUserfuncKappairr) {
      kappairrFunc(*data,kappairrArr);
    }
    if (haveUserfuncIrrGeometry) {
      irrFunc(*data,irrArr);
    }
  }

  // Loop on all of the directions
  LoopDir<IDIR>(t,dt);

  // Step 4: add source terms to the conserved variables (curvature, rotation, etc)
  if(haveSourceTerms) AddSourceTerms(t, dt);

  // Step 5: add drag when needed
  if(haveDrag) {
    if(!drag->IsImplicit()) {
      drag->AddDragForce(dt);
    }
  }

  // Step 6: add radiation source terms
  if(physics.radiation) {
    radsource->AddRadSource(dt);
  }

  if(physics.mhd) {
    if(physics.ndim >= 2) {
      // Compute the field evolution according to CT
      emf->CalcCornerEMF(t);
      if(resistivityStatus.isExplicit || ambipolarStatus.isExplicit) {
        emf->CalcNonidealEMF(t);
      }
      emf->EnforceEMFBoundary();
      #ifdef EVOLVE_VECTOR_POTENTIAL
        emf->EvolveVectorPotential(dt, Ve);
        emf->ComputeMagFieldFromA(Ve, Vs);
      #else
        emf->EvolveMagField(t, dt, Vs);
      #endif

      boundary->ReconstructVcField(Uc);
    }
  }

  idfx::popRegion();
}


// Evolve one step forward in time of forcing
template<typename Phys>
void Fluid<Phys>::EvolveForcing(const real t, const real dt) {
  idfx::pushRegion("Fluid::EvolveForcing");

  [[maybe_unused]] const Physics &physics = this->physics;
  auto Uc   = this->Uc;
  auto Vc   = this->Vc;
  auto forcingTerm = this->data->forcing->forcingTerm;

  idefix_for("EvolveForcing",
             data->beg[KDIR],data->end[KDIR],
             data->beg[JDIR],data->end[JDIR],
             data->beg[IDIR],data->end[IDIR],
            KOKKOS_LAMBDA (int k, int j, int i) {
            // 3 vector components (the former COMPONENTS macro is fixed to 3)
            for(int component = 0 ; component < 3 ; component++) {
              Uc(MX1+component,k,j,i) += dt * Vc(RHO,k,j,i) * forcingTerm(component,k,j,i);
              if(physics.haveEnergy) {
                //  rho * v . f
                Uc(ENG,k,j,i) += dt * Vc(RHO,k,j,i)
                                    * Vc(VX1+component,k,j,i)
                                    * forcingTerm(component,k,j,i);
              } // haveEnergy
            }
        });


  idfx::popRegion();
}

#endif //FLUID_EVOLVESTAGE_HPP_
