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

template <typename Phys, typename KP>
KOKKOS_INLINE_FUNCTION void K_ConsToPrim(real Vc[], real Uc[], const EquationOfState *eos) {
  Vc[RHO] = Uc[RHO];

  if constexpr(Phys::radiation) {
      //Check radiation energy positivity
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

  if constexpr(KP::mhd) {
    EXPAND( Vc[BX1] = Uc[BX1];  ,
            Vc[BX2] = Uc[BX2];  ,
            Vc[BX3] = Uc[BX3];  )
  }


  if constexpr(KP::haveEnergy) {
    real kin = HALF_F / Uc[RHO] * (EXPAND( Uc[MX1]*Uc[MX1]   ,
                                    + Uc[MX2]*Uc[MX2]  ,
                                    + Uc[MX3]*Uc[MX3]  ));

    if constexpr(KP::mhd) {
      real mag = HALF_F * (EXPAND( Uc[BX1]*Uc[BX1]   ,
                          + Uc[BX2]*Uc[BX2]  ,
                          + Uc[BX3]*Uc[BX3]  ));

      if (Uc[ENG]<=0.) {
        Kokkos::abort("ENG=0 in ConsToPrim");
      }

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
      if (Uc[ENG]<=0.) {
        Kokkos::abort("ENG=0 in ConsToPrim");
      }

      Vc[PRS] = eos->GetPressure(Uc[ENG] - kin, Uc[RHO]);
      // Check pressure positivity
      if(Vc[PRS]<= ZERO_F) {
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

template <typename Phys, typename KP>
KOKKOS_INLINE_FUNCTION void K_PrimToCons(real Uc[], real Vc[], const EquationOfState *eos) {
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

  if constexpr(KP::mhd) {
    EXPAND( Uc[BX1] = Vc[BX1];  ,
            Uc[BX2] = Vc[BX2];  ,
            Uc[BX3] = Vc[BX3];  )
  }


  if constexpr(KP::haveEnergy) {
    if constexpr(KP::mhd) {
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


// Runtime-physics version of K_ConsToPrim, for cold paths (e.g. the radiation
// source terms) where the gas physics is not known at compile time.
template <typename Phys>
KOKKOS_INLINE_FUNCTION void K_ConsToPrim(real Vc[], real Uc[], const EquationOfState *eos,
                                         const Physics &physics) {
  Vc[RHO] = Uc[RHO];

  if constexpr(Phys::radiation) {
      #ifdef SMALL_ER
      if(Uc[ER]<= ZERO_F) {
        Uc[ER] = SMALL_ER;
        Vc[ER] = Uc[ER];
      }
      #endif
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

      if (Uc[ENG]<=0.) {
        Kokkos::abort("ENG=0 in ConsToPrim");
      }

      Vc[PRS] = eos->GetPressure(Uc[ENG] - kin - mag, Uc[RHO]);
      if(Vc[PRS]<= ZERO_F) {
        #ifdef SMALL_PRESSURE_TEMPERATURE
          Vc[PRS] = SMALL_PRESSURE_TEMPERATURE*Vc[RHO];
        #else
          Vc[PRS] = SMALL_PRESSURE_FIX;
        #endif
        Uc[ENG] = eos->GetInternalEnergy(Vc[PRS],Vc[RHO]) + kin + mag;
      }
    } else { // Hydro case
      if (Uc[ENG]<=0.) {
        Kokkos::abort("ENG=0 in ConsToPrim");
      }
      Vc[PRS] = eos->GetPressure(Uc[ENG] - kin, Uc[RHO]);
      if(Vc[PRS]<= ZERO_F) {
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

// Convect Conservative to Primitive variable
template<typename Phys>
void Fluid<Phys>::ConvertConsToPrim() {
  const Physics &physics = this->physics;
  idfx::pushRegion("Fluid_"+prefix+"::ConvertConsToPrim");

  if(physics.mhd) {
    #ifdef EVOLVE_VECTOR_POTENTIAL
      emf->ComputeMagFieldFromA(Ve,Vs);
    #endif
    boundary->ReconstructVcField(Uc);
  }

  // Dispatch once on the host: the kernel is templated on KernelPhysics so that
  // physics branches are resolved at compile time inside the device kernel.
  if constexpr(Phys::dust) {
    ConvertConsToPrimKernel<KernelPhysics<false,false,false>>();
  } else if(physics.mhd) {
    if(physics.haveEnergy) ConvertConsToPrimKernel<KernelPhysics<true,true,false>>();
    else                    ConvertConsToPrimKernel<KernelPhysics<true,false,true>>();
  } else {
    if(physics.haveEnergy) ConvertConsToPrimKernel<KernelPhysics<false,true,false>>();
    else                    ConvertConsToPrimKernel<KernelPhysics<false,false,true>>();
  }

  if(haveTracer) {
    tracer->ConvertConsToPrim();
  }

  idfx::popRegion();
}

// ConsToPrim kernel, templated on the compile-time physics flags
template<typename Phys>
template<typename KP>
void Fluid<Phys>::ConvertConsToPrimKernel() {
  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Uc = this->Uc;
  EquationOfState eos;
  if(this->physics.hasEos) {
    eos = *(this->eos.get());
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

      K_ConsToPrim<Phys,KP>(V,U,&eos);

#pragma unroll
      for(int nv = 0 ; nv<NVAR_MAX; nv++) {
        Vc(nv,k,j,i) = V[nv];
      }
  });
}

// Convert Primitive to conservative variables
template<typename Phys>
void Fluid<Phys>::ConvertPrimToCons() {
  const Physics &physics = this->physics;
  idfx::pushRegion("Fluid::ConvertPrimToCons");

  // Dispatch once on the host (see ConvertConsToPrim)
  if constexpr(Phys::dust) {
    ConvertPrimToConsKernel<KernelPhysics<false,false,false>>();
  } else if(physics.mhd) {
    if(physics.haveEnergy) ConvertPrimToConsKernel<KernelPhysics<true,true,false>>();
    else                    ConvertPrimToConsKernel<KernelPhysics<true,false,true>>();
  } else {
    if(physics.haveEnergy) ConvertPrimToConsKernel<KernelPhysics<false,true,false>>();
    else                    ConvertPrimToConsKernel<KernelPhysics<false,false,true>>();
  }

  if(haveTracer) {
    tracer->ConvertPrimToCons();
  }

  idfx::popRegion();
}

// PrimToCons kernel, templated on the compile-time physics flags
template<typename Phys>
template<typename KP>
void Fluid<Phys>::ConvertPrimToConsKernel() {
  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Uc = this->Uc;
  EquationOfState eos;
  if(this->physics.hasEos) {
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

      K_PrimToCons<Phys,KP>(U,V,&eos);

#pragma unroll
      for(int nv = 0 ; nv<NVAR_MAX; nv++) {
        Uc(nv,k,j,i) = U[nv];
      }
  });
}

#endif //FLUID_CONVERTCONSTOPRIM_HPP_
