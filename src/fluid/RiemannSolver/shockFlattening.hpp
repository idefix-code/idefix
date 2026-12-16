// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/RiemannSolver/shockFlattening.hpp
//
// Last modified : 10/2023
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_RIEMANNSOLVER_SHOCKFLATTENING_HPP_
#define FLUID_RIEMANNSOLVER_SHOCKFLATTENING_HPP_

#include "fluid.hpp"
#include "../physics.hpp"
#include "eos.hpp"

enum class FlagShock{None, Shock};

using UserShockFunc = void (*) (DataBlock &, const real t, IdefixArray3D<FlagShock>&);

template<typename Phys>
class ShockFlattening {
 public:
  ShockFlattening(Fluid<Phys>*, real);
  ShockFlattening() {}

  void FindShock();

  Fluid<Phys> *hydro;
  Physics physics;  ///< runtime physics config (copied from the Fluid)
  EquationOfState *eos;
  IdefixArray3D<FlagShock> flagArray;
  bool isActive{false};
  real smoothing{0};

  void EnrollUserShockFlag(UserShockFunc);
  bool haveUserShockFlag{false};
  UserShockFunc userShockFunc{NULL};
};

template<typename Phys>
struct ShockFlattening_FindShockFunctor {
  //*****************************************************************
  // Functor constructor
  //*****************************************************************
  Physics physics;
  Geometry geometry{Geometry::Cartesian};

  explicit ShockFlattening_FindShockFunctor(ShockFlattening<Phys>  *sf) {
    physics = sf->hydro->physics;
    geometry = physics.geometry;
    flags = sf->flagArray;
    Vc = sf->hydro->Vc;
    smoothing = sf->smoothing;

    // All geometrical arrays are always allocated: assign them unconditionally
    dx1 = sf->hydro->data->dx[IDIR];
    dx2 = sf->hydro->data->dx[JDIR];
    dx3 = sf->hydro->data->dx[KDIR];
    Ax1 = sf->hydro->data->A[IDIR];
    Ax2 = sf->hydro->data->A[JDIR];
    Ax3 = sf->hydro->data->A[KDIR];
    dV  = sf->hydro->data->dV;
    if(physics.isothermal) {
      eos = *(sf->hydro->eos.get());
    }
  }
  //*****************************************************************
  // Functor Variables
  //*****************************************************************
  real smoothing;
  IdefixArray3D<FlagShock> flags;
  IdefixArray4D<real> Vc;
  IdefixArray1D<real> dx1, dx2, dx3;
  IdefixArray3D<real> Ax1,Ax2,Ax3, dV;

  EquationOfState eos;

  //*****************************************************************
  // Functor Operator
  //*****************************************************************
  KOKKOS_INLINE_FUNCTION void operator() (const int k, const int j,  const int i) const {
    const int ndim = physics.ndim;
    const Geometry geometry = physics.geometry;
    flags(k,j,i) = FlagShock::None;
    real divV;
    if(geometry == Geometry::Cartesian) {
      divV = (Vc(VX1,k,j,i+1) - Vc(VX1,k,j,i-1))/(2*dx1(i));
      if(ndim >= 2) {
        divV += (Vc(VX2,k,j+1,i) - Vc(VX2,k,j-1,i))/(2*dx2(j));
      }
      if(ndim == 3) {
        divV += (Vc(VX3,k+1,j,i) - Vc(VX3,k-1,j,i))/(2*dx3(k));
      }
    } else {
      divV = (Vc(VX1,k,j,i+1) + Vc(VX1,k,j,i))*Ax1(k,j,i+1) -
                  (Vc(VX1,k,j,i-1) + Vc(VX1,k,j,i))*Ax1(k,j,i);
      if(ndim>=2) divV += (Vc(VX2,k,j+1,i) + Vc(VX2,k,j,i))*Ax2(k,j+1,i) -
                          (Vc(VX2,k,j-1,i) + Vc(VX2,k,j,i))*Ax2(k,j,i);
      if(ndim==3) divV += (Vc(VX3,k+1,j,i) + Vc(VX3,k,j,i))*Ax3(k+1,j,i) -
                          (Vc(VX3,k-1,j,i) + Vc(VX3,k,j,i))*Ax3(k,j,i);
      divV = 0.5*divV/dV(k,j,i);
    }

    if(divV<ZERO_F) {
      [[maybe_unused]] real pmin, gradP;
      if(physics.isothermal) {
        real cs = eos.GetWaveSpeed(k,j,i);
        pmin = Vc(RHO,k,j,i)*cs*cs;
        cs = eos.GetWaveSpeed(k,j,i+1);
        real pR = Vc(RHO,k,j,i+1)*cs*cs;
        cs = eos.GetWaveSpeed(k,j,i-1);
        real pL = Vc(RHO,k,j,i-1)*cs*cs;

        pmin = FMIN(pmin,pL);
        pmin = FMIN(pmin,pR);

        gradP = FABS(pR - pL);
        if(ndim >= 2) {
          cs = eos.GetWaveSpeed(k,j+1,i);
          pR = Vc(RHO,k,j+1,i)*cs*cs;
          cs = eos.GetWaveSpeed(k,j-1,i);
          pL = Vc(RHO,k,j-1,i)*cs*cs;

          pmin = FMIN(pmin,pL);
          pmin = FMIN(pmin,pR);

          gradP += FABS(pR - pL);
        }
        if(ndim == 3) {
          cs = eos.GetWaveSpeed(k+1,j,i);
          pR = Vc(RHO,k+1,j,i)*cs*cs;
          cs = eos.GetWaveSpeed(k-1,j,i);
          pL = Vc(RHO,k-1,j,i)*cs*cs;

          pmin = FMIN(pmin,pL);
          pmin = FMIN(pmin,pR);

          gradP += FABS(pR - pL);
        }
      } else if(physics.haveEnergy) {
        pmin = Vc(PRS,k,j,i);
        pmin = FMIN(pmin,Vc(PRS,k,j,i+1));
        pmin = FMIN(pmin,Vc(PRS,k,j,i-1));
        gradP = FABS(Vc(PRS,k,j,i+1) - Vc(PRS,k,j,i-1));
        if(ndim >= 2) {
          pmin = FMIN(pmin,Vc(PRS,k,j+1,i));
          pmin = FMIN(pmin,Vc(PRS,k,j-1,i));
          gradP += FABS(Vc(PRS,k,j+1,i) - Vc(PRS,k,j-1,i));
        }
        if(ndim == 3) {
          pmin = FMIN(pmin,Vc(PRS,k+1,j,i));
          pmin = FMIN(pmin,Vc(PRS,k-1,j,i));
          gradP += FABS(Vc(PRS,k+1,j,i) - Vc(PRS,k-1,j,i));
        }
      } else if(physics.radiation) {
        pmin = Vc(ER,k,j,i);
        pmin = FMIN(pmin,Vc(ER,k,j,i+1));
        pmin = FMIN(pmin,Vc(ER,k,j,i-1));
        gradP = FABS(Vc(ER,k,j,i+1) - Vc(ER,k,j,i-1));
        if(ndim >= 2) {
          pmin = FMIN(pmin,Vc(ER,k,j+1,i));
          pmin = FMIN(pmin,Vc(ER,k,j-1,i));
          gradP += FABS(Vc(ER,k,j+1,i) - Vc(ER,k,j-1,i));
        }
        if(ndim == 3) {
          pmin = FMIN(pmin,Vc(ER,k+1,j,i));
          pmin = FMIN(pmin,Vc(ER,k-1,j,i));
          gradP += FABS(Vc(ER,k+1,j,i) - Vc(ER,k-1,j,i));
        }
      }
      if(physics.haveEnergy || physics.isothermal || physics.radiation) {
        if(gradP > smoothing*pmin) {
          flags(k,j,i) = FlagShock::Shock;
        }
      }
    }
  }
};


template<typename Phys>
ShockFlattening<Phys>::ShockFlattening(Fluid<Phys> *h, real smoothing) {
  physics = h->physics;
  hydro = h;
  flagArray = IdefixArray3D<FlagShock>("flagArray",h->data->np_tot[KDIR],
                                              h->data->np_tot[JDIR],
                                              h->data->np_tot[IDIR]);
  this->isActive = true;
  this->smoothing = smoothing;
}

template<typename Phys>
void ShockFlattening<Phys>::FindShock() {
  idfx::pushRegion("ShockFlattening::FindShock");

  auto func = ShockFlattening_FindShockFunctor<Phys>(this);

  auto beg = hydro->data->beg;
  auto end = hydro->data->end;
  const int ndim = physics.ndim;
  idefix_for("findshocks",
             beg[KDIR]-dirOffset(KDIR,ndim), end[KDIR]+dirOffset(KDIR,ndim),
             beg[JDIR]-dirOffset(JDIR,ndim), end[JDIR]+dirOffset(JDIR,ndim),
             beg[IDIR]-dirOffset(IDIR,ndim), end[IDIR]+dirOffset(IDIR,ndim),
             func);

  if (haveUserShockFlag) {
    userShockFunc(*this->hydro->data, this->hydro->data->t, this->flagArray);
  }
  idfx::popRegion();
}

template<typename Phys>
void ShockFlattening<Phys>::EnrollUserShockFlag(UserShockFunc myFunc) {
  this->haveUserShockFlag = true;
  this->userShockFunc = myFunc;
}

#endif // FLUID_RIEMANNSOLVER_SHOCKFLATTENING_HPP_
