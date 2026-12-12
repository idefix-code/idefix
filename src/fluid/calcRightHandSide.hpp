// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/calcRightHandSide.hpp
//
// Last modified : 11/2025
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023 - 2025)
// - Gaylor Wafflard <gaylor.wafflard@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2024)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_CALCRIGHTHANDSIDE_HPP_
#define FLUID_CALCRIGHTHANDSIDE_HPP_

#include "fluid.hpp"
#include "dataBlock.hpp"
#include "gravity.hpp"

template<typename Phys, int dir, typename KP>
struct Fluid_CorrectFluxFunctor {
  // Correct the flux to take into account non-cartesian geometries and Fargo
  //*****************************************************************
  // Functor constructor
  //*****************************************************************
  Physics physics;

  explicit Fluid_CorrectFluxFunctor (Fluid<Phys> *hydro, real dt) {
    physics = hydro->physics;
    Uc   = hydro->Uc;
    Vc   = hydro->Vc;
    Flux = hydro->FluxRiemann[dir];
    A    = hydro->data->A[dir];
    dV   = hydro->data->dV;
    x1m  = hydro->data->xl[IDIR];
    x1   = hydro->data->x[IDIR];
    sinx2m   = hydro->data->sinx2m;
    sinx2 = hydro->data->sinx2;

    this->dt = dt;
    // Fargo
    haveFargo  = hydro->data->haveFargo;
    if(haveFargo) {
      fargoVelocity = hydro->data->fargo->meanVelocity;
      fargoType = hydro->data->fargo->type;
    }

    // Rotation
    haveRotation = hydro->haveRotation;
    // disable rotation in cartesian geometry, as Coriolis is then treated as a source term
    if(physics.geometry == Geometry::Cartesian) {
      haveRotation = false;
    }
    Omega = hydro->OmegaZ;

    // Shearing box shear rate
    sbS = hydro->sbS;
  }

  //*****************************************************************
  // Functor Variables
  //*****************************************************************
  IdefixArray4D<real> Uc;
  IdefixArray4D<real> Vc;
  IdefixArray4D<real> Flux;
  IdefixArray3D<real> A;
  IdefixArray3D<real> dV;
  IdefixArray1D<real> x1m;
  IdefixArray1D<real> x1;
  IdefixArray1D<real> sinx2m;
  IdefixArray1D<real> sinx2;

  // Fargo
  IdefixArray2D<real> fargoVelocity;
  Fargo::FargoType fargoType;
  bool haveFargo;


  //Rotation
  bool haveRotation;
  real Omega;

  // shearingBox
  real sbS;

  // timestep
  real dt;

  //*****************************************************************
  // Functor Operator
  //*****************************************************************
  KOKKOS_INLINE_FUNCTION void operator() (const int k, const int j,  const int i) const {
      const int ndim = physics.ndim;
      const Geometry geometry = physics.geometry;
      // Add Fargo velocity to the fluxes
      if(haveFargo || haveRotation) {
        // Set mean advection direction
        int meanDir;
        if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
          meanDir = (ndim >= 2) ? JDIR : 0;
        } else if(geometry == Geometry::Spherical) {
          meanDir = (ndim == 3) ? KDIR : 0;
        } else {
          meanDir = 0;
        }

        // set mean advection velocity
        real meanV = ZERO_F;
        if constexpr(dir == IDIR) {
          if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
            if(ndim >= 2) {
              if(haveFargo) {
                if(fargoType==Fargo::userdef) {
                  meanV = HALF_F*(fargoVelocity(k,i-1)+fargoVelocity(k,i));
                } else if(fargoType==Fargo::shearingbox) {
                  meanV = sbS * x1m(i);
                }
              }
              if(geometry != Geometry::Cartesian) {
              if(haveRotation) {
                meanV += x1m(i)*Omega;
              }
              }
            }
          } else if(geometry == Geometry::Spherical) {
            if(ndim == 3) {
              if(haveFargo) {
                meanV = HALF_F*(fargoVelocity(j,i-1)+fargoVelocity(j,i));
              }
              if(haveRotation) {
                meanV += x1m(i)*sinx2(j)*Omega;
              }
            }
          }
        }
        if(geometry == Geometry::Spherical) {
          if(ndim == 3) {
          if constexpr (dir == JDIR) {
            if(haveFargo) {
              meanV = HALF_F*(fargoVelocity(j-1,i)+fargoVelocity(j,i));
            }
            if(haveRotation) {
              meanV += x1(i)*sinx2m(j)*Omega;
            }
          }
          }
        } else if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
          if(ndim >= 2) {
          if constexpr (dir == KDIR) {
            if(haveFargo) {
              if(fargoType==Fargo::userdef) {
                meanV = HALF_F*(fargoVelocity(k-1,i)+fargoVelocity(k,i));
              } else if (fargoType==Fargo::shearingbox) {
                meanV = sbS*x1(i);
              }
            }
          }
          }
        }

        // Should do nothing along meanV direction, automatically satisfied
        // since in that case meanV=0
        if constexpr(KP::haveEnergy) {
          // Mignone (2012): second and third term of rhs of (25)
          Flux(ENG,k,j,i) += meanV * (HALF_F*meanV*Flux(RHO,k,j,i) + Flux(MX1+meanDir,k,j,i));
        }
        // Mignone+2012: second term of rhs of (24)
        Flux(MX1+meanDir,k,j,i) += meanV * Flux(RHO,k,j,i);
      } // Fargo & Rotation corrections

      //////////////////////////////////////////////
      // Define correction factor for the fluxes
      //////////////////////////////////////////////

      real Ax[NVAR_MAX]; // corrected Area
      #pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX ; nv++) Ax[nv] = A(k,j,i);

      // Curvature terms
      if(geometry == Geometry::Polar || geometry == Geometry::Cylindrical) {
        if constexpr (dir==IDIR) {
          // Conserve angular momentum, hence flux is R*Bphi
          Ax[iMPHI(geometry)] *= FABS(x1m(i));
          if constexpr(KP::mhd) {
            Ax[iBPHI(geometry)] = 1.0;    // corrected Flux is simply Bphi
          }
        }
      }

      if(geometry == Geometry::Spherical) {
        if constexpr(dir==IDIR) {
          Ax[iMPHI(geometry)] *= FABS(x1m(i));
          if constexpr(KP::mhd) {
            EXPAND(                                            ,
                Ax[iBTH(geometry)]  = x1m(i);  ,
                Ax[iBPHI(geometry)]  = x1m(i); )
          }// physics.mhd
        } else if constexpr (dir==JDIR) {
              Ax[iMPHI(geometry)] *= FABS(sinx2m(j));
              if constexpr(KP::mhd) {
                Ax[iBPHI(geometry)] = 1.0; // corrected Flux is simply Bphi
              }
        }
      }

      // Finally correct the flux
      #pragma unroll
      for(int nv = 0 ; nv < NVAR_MAX ; nv++) {
        Flux(nv,k,j,i) = Flux(nv,k,j,i) * Ax[nv];
      }
    }
};



template<typename Phys, int dir, typename KP>
struct Fluid_CalcRHSFunctor {
  //*****************************************************************
  // Functor constructor
  //*****************************************************************
  Physics physics;

  explicit Fluid_CalcRHSFunctor (Fluid<Phys> *hydro, real dt) {
    physics = hydro->physics;
    Uc   = hydro->Uc;
    Vc   = hydro->Vc;
    Flux = hydro->FluxRiemann[dir];
    A    = hydro->data->A[dir];
    dV   = hydro->data->dV;
    x1m  = hydro->data->xl[IDIR];
    x1   = hydro->data->x[IDIR];

    rt   = hydro->data->rt;
    dmu  = hydro->data->dmu;
    sinx2m   = hydro->data->sinx2m;
    sinx2 = hydro->data->sinx2;
    dx   = hydro->data->dx[dir];
    dx2  = hydro->data->dx[JDIR];
    invDt = hydro->InvDt;
    cMax = hydro->cMax;
    dMax = hydro->dMax;
    this->dt = dt;

    // Grid coarsening
    if(hydro->data->haveGridCoarsening) {
      haveGridCoarsening = hydro->data->coarseningDirection[dir];
      coarseningLevel = hydro->data->coarseningLevel[dir];
    }

    if(hydro->data->haveGravity) {
      // Gravitational potential
      phiP = hydro->data->gravity->phiP;
      needPotential = hydro->data->gravity->havePotential;

      // BodyForce
      bodyForce = hydro->data->gravity->bodyForceVector;
      needBodyForce = hydro->data->gravity->haveBodyForce;
    }

    // parabolic terms
    haveParabolicTerms = hydro->haveExplicitParabolicTerms;

    // Viscosity  (source term only when non-cartesian geometry)
    haveViscosity = hydro->viscosityStatus.isExplicit;
    if(haveViscosity) viscSrc = hydro->viscosity->viscSrc;

    // BragViscosity  (source term only when non-cartesian geometry)
    haveBragViscosity = hydro->bragViscosityStatus.isExplicit;
    if(haveBragViscosity) bragViscSrc = hydro->bragViscosity->bragViscSrc;

    // Fargo
    haveFargo  = hydro->data->haveFargo;
    if(haveFargo) {
      fargoVelocity = hydro->data->fargo->meanVelocity;
      fargoType = hydro->data->fargo->type;
    }

    // Rotation
    haveRotation = hydro->haveRotation;
    // disable rotation in cartesian geometry, as Coriolis is then treated as a source term
    if(physics.geometry == Geometry::Cartesian) {
      haveRotation = false;
    }
    Omega = hydro->OmegaZ;

    // Shearing box shear rate
    sbS = hydro->sbS;
  }
  //*****************************************************************
  // Functor Variables
  //*****************************************************************
  IdefixArray4D<real> Uc;
  IdefixArray4D<real> Vc;
  IdefixArray4D<real> Flux;
  IdefixArray3D<real> A;
  IdefixArray3D<real> dV;
  IdefixArray1D<real> x1m;
  IdefixArray1D<real> x1;

  IdefixArray1D<real> rt;
  IdefixArray1D<real> dmu;
  IdefixArray1D<real> sinx2m;
  IdefixArray1D<real> sinx2;
  IdefixArray1D<real> dx;
  IdefixArray1D<real> dx2;
  IdefixArray3D<real> invDt;
  IdefixArray3D<real> cMax;
  IdefixArray3D<real> dMax;
  IdefixArray4D<real> viscSrc;

  // Grid coarsening
  bool haveGridCoarsening{false};
  IdefixArray2D<int> coarseningLevel;

  // Gravitational potential
  IdefixArray3D<real> phiP;
  bool needPotential{false};

  // BodyForce
  IdefixArray4D<real> bodyForce;
  bool needBodyForce{false};

  // parabolic terms
  bool haveParabolicTerms{false};

  // Viscosity  (source term only when non-cartesian geometry)
  bool haveViscosity{false};

  // BragViscosity  (source term only when non-cartesian geometry)
  IdefixArray4D<real> bragViscSrc;
  bool haveBragViscosity{false};

  // Fargo
  IdefixArray2D<real> fargoVelocity;
  Fargo::FargoType fargoType;
  bool haveFargo;


  //Rotation
  bool haveRotation;
  real Omega;

  // shearingBox
  real sbS;

  // timestep
  real dt;

  //*****************************************************************
  // Functor Operator
  //*****************************************************************
  KOKKOS_INLINE_FUNCTION void operator() (const int k, const int j,  const int i) const {
    const int ndim = physics.ndim;
    const Geometry geometry = physics.geometry;
    const int ioffset = (dir==IDIR) ? 1 : 0;
    const int joffset = (dir==JDIR) ? 1 : 0;
    const int koffset = (dir==KDIR) ? 1 : 0;

    real dtdV=dt / dV(k,j,i);
    real rhs[NVAR_MAX];

    #pragma unroll
    for(int nv = 0 ; nv < NVAR_MAX ; nv++) {
      rhs[nv] = -  dtdV*(Flux(nv, k+koffset, j+joffset, i+ioffset) - Flux(nv, k, j, i));
    }

    if(geometry != Geometry::Cartesian) {
      if constexpr(dir==IDIR) {
        if(geometry != Geometry::Cartesian) {
          rhs[iMPHI(geometry)] = rhs[iMPHI(geometry)] / x1(i);
        }
        if constexpr(KP::mhd) {
          if((geometry == Geometry::Polar || geometry == Geometry::Cylindrical)) {
            rhs[iBPHI(geometry)] = - dt / dx(i) * (Flux(iBPHI(geometry), k, j, i+1) - Flux(iBPHI(geometry), k, j, i) );

          } else if((geometry == Geometry::Spherical)) {
            real q = dt / (x1(i)*dx(i));
            EXPAND(                                                                       ,
                  rhs[iBTH(geometry)]  = -q * ((Flux(iBTH(geometry), k, j, i+1)  - Flux(iBTH(geometry), k, j, i) ));  ,
                  rhs[iBPHI(geometry)] = -q * ((Flux(iBPHI(geometry), k, j, i+1) - Flux(iBPHI(geometry), k, j, i) )); )
          }
        } // MHD
      } else if constexpr(dir==JDIR) {
        if(geometry == Geometry::Spherical) {
          rhs[iMPHI(geometry)] /= FABS(sinx2(j));
          if constexpr(KP::mhd) {
            rhs[iBPHI(geometry)] = -dt / (x1(i)*dx(j)) * (Flux(iBPHI(geometry), k, j+1, i) - Flux(iBPHI(geometry), k, j, i));
          } // MHD
        }
      }
      // Nothing for KDIR
    }


    // Fargo terms to enfore conservation (actually substract back what was added in
    // Totalflux loop)
    if(haveFargo || haveRotation) {
      // fetch fargo velocity when required
      real meanV = ZERO_F;
      int meanDir;
      if(geometry == Geometry::Polar || geometry == Geometry::Cartesian) {
        meanDir = (ndim >= 2) ? JDIR : 0;
        if(ndim >= 2) {
          if((dir==IDIR || dir == KDIR) && haveFargo) {
            if(fargoType==Fargo::userdef) {
              meanV = fargoVelocity(k,i);
            } else if(fargoType==Fargo::shearingbox) {
              meanV = sbS * x1(i);
            }
          }
          if(geometry != Geometry::Cartesian) {
          if((dir==IDIR) && haveRotation) {
            meanV += Omega*x1(i);
          }
          }
        }
      } else if(geometry == Geometry::Spherical) {
        meanDir = (ndim == 3) ? KDIR : 0;
        if(ndim == 3) {
          if((dir==IDIR || dir == JDIR) && haveFargo) meanV = fargoVelocity(j,i);
          if((dir==IDIR || dir == JDIR) && haveRotation) {
            meanV += Omega*x1(i)*sinx2(j);
          }
        }
      } else {
        meanDir = 0;
      }
      // NB: MX1+meanDir = iMPHI(geometry)
      // Mignone+2012, rhs of eq. 24, last term
      rhs[MX1+meanDir] -= meanV*rhs[RHO];
      if constexpr(KP::haveEnergy) {
        // Mignone+2012, rhs of eq.25, 4th and 5th term. NB: rhs[MX1+meanDir] is alreay the
        // divergence of the *total* Momentum Flux F_my+w F_rho
        rhs[ENG] -= meanV * ( HALF_F*meanV*rhs[RHO] + rhs[MX1+meanDir]);
      }
    }

    if(geometry != Geometry::Cartesian) {
      // Viscosity source terms
      if(haveViscosity) {
        #pragma unroll
        for(int nv = 0 ; nv < 3 ; nv++) {
          rhs[nv + VX1] += dt*viscSrc(nv,k,j,i);
        }
      } else if(haveBragViscosity) {
        #pragma unroll
        for(int nv = 0 ; nv < 3 ; nv++) {
          rhs[nv + VX1] += dt*bragViscSrc(nv,k,j,i);
        }
      }
    }

    // elmentary length for gradient computations
    const int ig = ioffset*i + joffset*j + koffset*k;
    real dl = dx(ig);
    if(geometry == Geometry::Polar) {
      if constexpr (dir==JDIR)
        dl = dl*x1(i);

    } else if(geometry == Geometry::Spherical) {
      if constexpr(dir==JDIR)
        dl = dl*rt(i);
      else if constexpr(dir==KDIR)
          dl = dl*rt(i)*dmu(j)/dx2(j);
    }

    // Potential terms
    if(needPotential) {
      real dphi;
      if constexpr (dir==IDIR) {
        // Gravitational force in direction i
        dphi = - 1.0/12.0 * (
                      - phiP(k,j,i+2) + 8.0 * phiP(k,j,i+1)
                      - 8.0*phiP(k,j,i-1) + phiP(k,j,i-2));
      }
      if constexpr (dir==JDIR) {
        // Gravitational force in direction j
        dphi = - 1.0/12.0 * (
                      - phiP(k,j+2,i) + 8.0 * phiP(k,j+1,i)
                      - 8.0*phiP(k,j-1,i) + phiP(k,j-2,i));
      }
      if constexpr (dir==KDIR) {
        // Gravitational force in direction k
        dphi = - 1.0/12.0 * (
                      - phiP(k+2,j,i) + 8.0 * phiP(k+1,j,i)
                      - 8.0*phiP(k-1,j,i) + phiP(k-2,j,i));
      }
      rhs[MX1+dir] += dt * Vc(RHO,k,j,i) * dphi /dl;

      if constexpr(KP::haveEnergy) {
        // Add gravitational force work as a source term
        // This is equivalent to rho * v . nabla(phi)
        // (note that Flux has already been multiplied by A)
        rhs[ENG] += HALF_F * dtdV  *
                  (Flux(RHO,k,j,i) + Flux(RHO, k+koffset, j+joffset, i+ioffset)) * dphi;
      }
    }

    // Body force
    if(needBodyForce) {
      real bf = bodyForce(dir,k,j,i);
      if(geometry == Geometry::Cartesian) {
        if(haveFargo && dir==IDIR) {
          // Remove Body force that is already compensated by Fargo shear*Rotation
          bf -= -2*Omega*sbS * x1(i);
        }
      }
      rhs[MX1+dir] += dt * Vc(RHO,k,j,i) * bf;
      if constexpr(KP::haveEnergy) {
        //  rho * v . f, where rhov is taken as a  volume average of Flux(RHO)
        rhs[ENG] += HALF_F * dtdV * dl *
                      (Flux(RHO,k,j,i) + Flux(RHO, k+koffset, j+joffset, i+ioffset)) * bf;
      } // Pressure

      // Particular cases if we do not sweep all of the components
      if(ndim == 1) {
        EXPAND(                                                           ,
                  rhs[MX2] += dt * Vc(RHO,k,j,i) * bodyForce(JDIR,k,j,i);   ,
                  rhs[MX3] += dt * Vc(RHO,k,j,i) * bodyForce(KDIR,k,j,i);    )
        if constexpr(KP::haveEnergy) {
          rhs[ENG] += dt * (EXPAND( ZERO_F                                              ,
                                    + Vc(RHO,k,j,i) * Vc(VX2,k,j,i) * bodyForce(JDIR,k,j,i)   ,
                                    + Vc(RHO,k,j,i) * Vc(VX3,k,j,i) * bodyForce(KDIR,k,j,i) ));
        }
      }
      if(ndim == 2) {
        // Only add this term once!
        if constexpr (dir==JDIR) {
          rhs[MX3] += dt * Vc(RHO,k,j,i) * bodyForce(KDIR,k,j,i);
          if constexpr(KP::haveEnergy) {
            rhs[ENG] += dt * Vc(RHO,k,j,i) * Vc(VX3,k,j,i) * bodyForce(KDIR,k,j,i);
          }
        }
      }
    }


    // Timestep computation
    // Change elementary grid spacing according to local coarsening level.
    if(haveGridCoarsening) {
      int factor;
      //factor = 2^(coarsening-1)
      if constexpr (dir==IDIR) {
        factor = 1 << (coarseningLevel(k,j) - 1);
      }
      if constexpr (dir==JDIR) {
        factor = 1 << (coarseningLevel(k,i) - 1);
      }
      if constexpr (dir==KDIR) {
        factor = 1 << (coarseningLevel(j,i) - 1);
      }
      dl = dl * factor;
    }

    // Compute dt from max signal speed
    invDt(k,j,i) = invDt(k,j,i) + HALF_F*(cMax(k+koffset,j+joffset,i+ioffset)
                  + cMax(k,j,i)) / (dl);

    if(haveParabolicTerms) {
      invDt(k,j,i) = invDt(k,j,i) + TWO_F* FMAX(dMax(k+koffset,j+joffset,i+ioffset),
                                                  dMax(k,j,i)) / (dl*dl);
    }


    // Evolve the field components
    #pragma unroll
    for(int nv = 0 ; nv < NVAR_MAX ; nv++) {
      // Do not evolve the field components if they are computed by CT (i.e. if they are in Vs)
      if(nv == BX1) { continue; }
      if(ndim>=2 && nv == BX2) { continue; }
      if(ndim==3 && nv == BX3) { continue; }


      Uc(nv,k,j,i) = Uc(nv,k,j,i) + rhs[nv];
    }
  }
};



// Compute the right handside in direction dir from conservative equation, with timestep dt
template<typename Phys>
template<int dir>
void Fluid<Phys>::CalcRightHandSide(real t, real dt) {
  idfx::pushRegion("Fluid_"+prefix+"::CalcRightHandSide");

  // Update fargo velocity when needed
  if(data->haveFargo && data->fargo->type == Fargo::userdef) {
    data->fargo->GetFargoVelocity(t);
  }

  const Physics &physics = this->physics;
  // Dispatch once on the host: the functors are templated on KernelPhysics so that
  // physics branches are compile-time (if constexpr) inside the device kernels.
  if constexpr(Phys::dust) {
    CalcRightHandSideKernels<dir, KernelPhysics<false,false,false>>(t, dt);
  } else if(physics.mhd) {
    if(physics.haveEnergy) CalcRightHandSideKernels<dir, KernelPhysics<true,true,false>>(t, dt);
    else                    CalcRightHandSideKernels<dir, KernelPhysics<true,false,true>>(t, dt);
  } else {
    if(physics.haveEnergy) CalcRightHandSideKernels<dir, KernelPhysics<false,true,false>>(t, dt);
    else                    CalcRightHandSideKernels<dir, KernelPhysics<false,false,true>>(t, dt);
  }

  idfx::popRegion();
}

// RHS kernels (flux correction + conserved update), templated on the compile-time
// physics flags
template<typename Phys>
template<int dir, typename KP>
void Fluid<Phys>::CalcRightHandSideKernels(real t, real dt) {
  auto fluxCorrection = Fluid_CorrectFluxFunctor<Phys,dir,KP>(this,dt);

  /////////////////////////////////////////////////////////////////////////////
  // Flux correction (for fargo/non-cartesian geometry)
  /////////////////////////////////////////////////////////////////////////////
  const int ioffset = (dir==IDIR) ? 1 : 0;
  const int joffset = (dir==JDIR) ? 1 : 0;
  const int koffset = (dir==KDIR) ? 1 : 0;
  idefix_for("Correct Flux",
             data->beg[KDIR],data->end[KDIR]+koffset,
             data->beg[JDIR],data->end[JDIR]+joffset,
             data->beg[IDIR],data->end[IDIR]+ioffset,
              fluxCorrection);


  // If user has requested specific flux functions for the boundaries, here they come
  if(boundary->haveFluxBoundary) boundary->EnforceFluxBoundaries(dir,t);

  auto calcRHS = Fluid_CalcRHSFunctor<Phys,dir,KP>(this,dt);
  /////////////////////////////////////////////////////////////////////////////
  // Final conserved quantity budget from fluxes divergence
  /////////////////////////////////////////////////////////////////////////////
  idefix_for("CalcRightHandSide",
             data->beg[KDIR],data->end[KDIR],
             data->beg[JDIR],data->end[JDIR],
             data->beg[IDIR],data->end[IDIR],
              calcRHS);
}

#endif // FLUID_CALCRIGHTHANDSIDE_HPP_
