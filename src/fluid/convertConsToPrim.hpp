// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/convertConsToPrim.hpp
//
// Last modified : 10/2023
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_CONVERTCONSTOPRIM_HPP_
#define FLUID_CONVERTCONSTOPRIM_HPP_

#include "fluid.hpp"
#include "dataBlock.hpp"
#include "tracer.hpp"
#include "lim_fluxRad.hpp"

template <typename Phys>
KOKKOS_INLINE_FUNCTION void K_ConsToPrim(real Vc[], real Uc[], const EquationOfState *eos,
                                         const Physics &physics) {
  Vc[RHO] = Uc[RHO];

  if(physics.radiation) {
      //Check radiation energy posivity
      #ifdef SMALL_ER
      if(Uc[ER]<= ZERO_F) {
        Uc[ER] = SMALL_ER;
        Vc[ER] = Uc[ER];
      }
      #endif

      //K_LimitRadFlux(Uc);

      EXPAND( Vc[FR1] = Uc[FR1];  ,
              Vc[FR2] = Uc[FR2];  ,
              Vc[FR3] = Uc[FR3];  )
  } else {
      EXPAND( Vc[VX1] = Uc[MX1]/Uc[RHO];  ,
              Vc[VX2] = Uc[MX2]/Uc[RHO];  ,
              Vc[VX3] = Uc[MX3]/Uc[RHO];  )
  }

  if(physics.mhd) {
    EXPAND( Vc[BX1] = Uc[BX1];  ,
            Vc[BX2] = Uc[BX2];  ,
            Vc[BX3] = Uc[BX3];  )
  }


  if(physics.haveEnergy) {
    real kin = HALF_F / Uc[RHO] * (EXPAND( Uc[MX1]*Uc[MX1]   ,
                                    + Uc[MX2]*Uc[MX2]  ,
                                    + Uc[MX3]*Uc[MX3]  ));

    if(physics.mhd) {
      real mag = HALF_F * (EXPAND( Uc[BX1]*Uc[BX1]   ,
                          + Uc[BX2]*Uc[BX2]  ,
                          + Uc[BX3]*Uc[BX3]  ));

      Vc[PRS] = eos->GetPressure(Uc[ENG] - kin - mag, Uc[RHO]);

      // Check pressure positivity
      if(Vc[PRS]<= ZERO_F) {
        #ifdef SMALL_PRESSURE_TEMPERATURE
          Vc[PRS] = SMALL_PRESSURE_TEMPERATURE*Vc[RHO];
        #else
          Vc[PRS] = SMALL_PRESSURE_FIX;
        #endif

          Uc[ENG] = eos->GetInternalEnergy(Vc[PRS],Vc[RHO]) + kin + mag;
      }

    } else { // Hydro case
      Vc[PRS] = eos->GetPressure(Uc[ENG] - kin, Uc[RHO]);
      // Check pressure positivity
      if(Vc[PRS]<= ZERO_F) {
        if (Uc[ENG]<=0.) {
          //std::printf("Uc[ENG]=%e kin=%e VX1=%e VX2=%e VX3=%e RHO=%e PRS=%e\n",
          //            Uc[ENG],kin,Vc[VX1],Vc[VX2],Vc[VX3],Vc[RHO],Vc[PRS]);
          //throw std::runtime_error(std::string("ENG=0 in ConsToPrim"));
          Kokkos::abort("ENG=0 in ConsToPrim");
        }
        #ifdef SMALL_PRESSURE_TEMPERATURE
          Vc[PRS] = SMALL_PRESSURE_TEMPERATURE*Vc[RHO];
        #else
          Vc[PRS] = SMALL_PRESSURE_FIX;
        #endif

          Uc[ENG] = eos->GetInternalEnergy(Vc[PRS],Vc[RHO]) + kin;
      }
    } // MHD
  } // Have Energy
}

template <typename Phys>
KOKKOS_INLINE_FUNCTION void K_PrimToCons(real Uc[], real Vc[], const EquationOfState *eos,
                                         const Physics &physics) {
  Uc[RHO] = Vc[RHO];

  if constexpr(Phys::radiation) {
      //K_LimitRadFlux(Vc);

      EXPAND( Uc[MX1] = Vc[VX1];  ,
              Uc[MX2] = Vc[VX2];  ,
              Uc[MX3] = Vc[VX3];  )
  } else {
      EXPAND( Uc[MX1] = Vc[VX1]*Vc[RHO];  ,
              Uc[MX2] = Vc[VX2]*Vc[RHO];  ,
              Uc[MX3] = Vc[VX3]*Vc[RHO];  )
  }

  if(physics.mhd) {
    EXPAND( Uc[BX1] = Vc[BX1];  ,
            Uc[BX2] = Vc[BX2];  ,
            Uc[BX3] = Vc[BX3];  )
  }


  if(physics.haveEnergy) {
    if(physics.mhd) {
      Uc[ENG] = eos->GetInternalEnergy(Vc[PRS],Vc[RHO])
                + HALF_F * Vc[RHO] * (EXPAND( Vc[VX1]*Vc[VX1]  ,
                                            + Vc[VX2]*Vc[VX2]  ,
                                            + Vc[VX3]*Vc[VX3]  ))
                + HALF_F * (EXPAND( Uc[BX1]*Uc[BX1]  ,
                                  + Uc[BX2]*Uc[BX2]  ,
                                  + Uc[BX3]*Uc[BX3]  ));
    } else {
      Uc[ENG] = eos->GetInternalEnergy(Vc[PRS],Vc[RHO])
                + HALF_F * Vc[RHO] * (EXPAND( Vc[VX1]*Vc[VX1]  ,
                                            + Vc[VX2]*Vc[VX2]  ,
                                            + Vc[VX3]*Vc[VX3]  ));
    } //MHD
  } // Energy
}


// Convect Conservative to Primitive variable
template<typename Phys>
void Fluid<Phys>::ConvertConsToPrim() {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::pushRegion("Fluid_"+prefix+"::ConvertConsToPrim");

  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Uc = this->Uc;
  EquationOfState eos;
  if(physics.hasEos) {
    eos = *(this->eos.get());
  }

  if(physics.mhd) {
    #ifdef EVOLVE_VECTOR_POTENTIAL
      emf->ComputeMagFieldFromA(Ve,Vs);
    #endif
    boundary->ReconstructVcField(Uc);
  }

  idefix_for("ConsToPrim",
             0,data->np_tot[KDIR],
             0,data->np_tot[JDIR],
             0,data->np_tot[IDIR],
    KOKKOS_LAMBDA (int k, int j, int i) {
      real U[NVAR_MAX];
      real V[NVAR_MAX];

#pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX; nv++) {
        U[nv] = Uc(nv,k,j,i);
      }

      K_ConsToPrim<Phys>(V,U,&eos,physics);

#pragma unroll
      for(int nv = 0 ; nv<NVAR_MAX; nv++) {
        Vc(nv,k,j,i) = V[nv];
      }
  });

  if(haveTracer) {
    tracer->ConvertConsToPrim();
  }

  idfx::popRegion();
}

// Convert Primitive to conservative variables
template<typename Phys>
void Fluid<Phys>::ConvertPrimToCons() {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::pushRegion("Fluid_"+prefix+"::ConvertPrimToCons");

  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Uc = this->Uc;
  EquationOfState eos;
  if(physics.hasEos) {
    eos = *(this->eos.get());
  }

  idefix_for("ConvertPrimToCons",
             0,data->np_tot[KDIR],
             0,data->np_tot[JDIR],
             0,data->np_tot[IDIR],
    KOKKOS_LAMBDA (int k, int j, int i) {
      real U[NVAR_MAX];
      real V[NVAR_MAX];

#pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX; nv++) {
        V[nv] = Vc(nv,k,j,i);
      }

      K_PrimToCons<Phys>(U,V,&eos,physics);

#pragma unroll
      for(int nv = 0 ; nv<NVAR_MAX; nv++) {
        Uc(nv,k,j,i) = U[nv];
      }
  });

  if(haveTracer) {
    tracer->ConvertPrimToCons();
  }

  idfx::popRegion();
}

#endif //FLUID_CONVERTCONSTOPRIM_HPP_
