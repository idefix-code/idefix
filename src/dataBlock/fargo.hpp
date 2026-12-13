// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/dataBlock/fargo.hpp
//
// Last modified : 12/2025
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021 - 2025)
// - Gaylor Wafflard <gaylor.wafflard@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2024)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef DATABLOCK_FARGO_HPP_
#define DATABLOCK_FARGO_HPP_

#include <vector>
#include "idefix.hpp"
#ifdef WITH_MPI
  #include "exchanger.hpp"
#endif

#include "physics.hpp"
#include "slopeLimiter.hpp"

// Forward class hydro declaration
template <typename Phys> class Fluid;
using Hydro = Fluid<DefaultPhysics>;
class DataBlock;

using FargoVelocityFunc = void (*) (DataBlock &, IdefixArray2D<real> &);



class Fargo {
 public:
  enum FargoType {none, userdef, shearingbox};
  Fargo(Input &, int, DataBlock*);  // Initialisation
  void ShiftSolution(const real t, const real dt);  // Effectively shift the solution
  void SubstractVelocity(const real);
  void AddVelocity(const real);
  void EnrollVelocity(FargoVelocityFunc);
  void CheckMaxDisplacement();
  void ShowConfig();

// For internal use
  template <typename Phys>
  void AddVelocityFluid(const real, Fluid<Phys>* );

  template <typename Phys>
  void SubstractVelocityFluid(const real, Fluid<Phys>* );

  template <typename Phys>
  void ShiftFluid(const real t, const real dt, Fluid<Phys>* );

  template <typename Phys>
  void StoreToScratch(Fluid<Phys>*);

  void GetFargoVelocity(real);

  IdefixArray2D<real> meanVelocity;
  FargoType type{none};                 // By default, Fargo is disabled

 private:
  friend Hydro;
  DataBlock *data;

  IdefixArray4D<real> scrhUc;
  IdefixArray4D<real> scrhVs;

#ifdef WITH_MPI
  Exchanger mpiExchanger;                      // Fargo-specific MPI layer
#endif

  std::array<int,3> beg;
  std::array<int,3> end;
  std::array<int,3> nghost;
  int maxShift;                         //< maximum number of cells along which we plan to shift.
  real dtMax{0};                        //< Maximum allowable dt for a given Fargo velocity
                                        //< when domain decomposition is enabled
  bool velocityHasBeenComputed{false};
  bool haveDomainDecomposition{false};
  bool highOrderFargo{
    #ifdef HIGH_ORDER_FARGO
      true
    #else
      false
    #endif
  };  ///< use the PPM advection scheme ([Fargo] highOrder; default: the
      ///< -DIdefix_HIGH_ORDER_FARGO build value)

  FargoVelocityFunc fargoVelocityFunc{NULL};  // The user-defined fargo velocity function
};


// The two Fargo advection schemes (ADR 0004): FargoFluxPPM is selected at runtime by
// [Fargo] highOrder = yes, independently of [Grid] reconstruction.
KOKKOS_INLINE_FUNCTION real FargoFluxPPM(const IdefixArray4D<real> &Vin, int n, int k, int j, int i,
                                      int so, int ds, int sbeg, real eps,
                                      bool haveDomainDecomposition, Geometry geometry) {
  // compute shifted indices, taking into account the fact that we're periodic
  int sop1 = so+1;
  if(!haveDomainDecomposition && (sop1-sbeg >= ds)) sop1 = sop1-ds;
  int sop2 = sop1+1;
  if(!haveDomainDecomposition && (sop2-sbeg >= ds)) sop2 = sop2-ds;

  int som1 = so-1;
  if(!haveDomainDecomposition && (som1-sbeg< 0 )) som1 = som1+ds;
  int som2 = som1-1;
  if(!haveDomainDecomposition && (som2-sbeg< 0 )) som2 = som2+ds;

  real q0,qm1, qp1, qm2, qp2;
  if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
    q0 = Vin(n,k,so,i);
    qm1 = Vin(n,k,som1,i);
    qp1 = Vin(n,k,sop1,i);
    qm2 = Vin(n,k,som2,i);
    qp2 = Vin(n,k,sop2,i);
  } else if(geometry == Geometry::Spherical) {
    q0 = Vin(n,so,j,i);
    qm1 = Vin(n,som1,j,i);
    qp1 = Vin(n,sop1,j,i);
    qm2 = Vin(n,som2,j,i);
    qp2 = Vin(n,sop2,j,i);
  }

  real qp, qm;
  SlopeLimiter<>::getPPMStates(qm2,qm1,q0,qp1,qp2, qm, qp);

  real dqp = qp-q0;
  real dqm = qm-q0;

  real dqc = dqp - dqm;
  real d2q = dqp + dqm;

  real F;
  if(eps > 0.0) {
    F = eps*(qp - 0.5*eps*(dqc + d2q*(3.0 - 2.0*eps)));
  } else {
    F = eps*(qm - 0.5*eps*(dqc - d2q*(3.0 + 2.0*eps)));
  }

  return(F);
}

KOKKOS_INLINE_FUNCTION real FargoFluxPLM(const IdefixArray4D<real> &Vin, int n, int k, int j, int i,
                                      int so, int ds, int sbeg, real eps,
                                      bool haveDomainDecomposition, Geometry geometry) {
  // compute shifted indices, taking into account the fact that we're periodic
  int sop1 = so+1;
  if(!haveDomainDecomposition && (sop1-sbeg >= ds)) sop1 = sop1-ds;
  int som1 = so-1;
  if(!haveDomainDecomposition && (som1-sbeg< 0 )) som1 = som1+ds;
  int sign = (eps>=0) ? 1 : -1;
  real F, dqm, dqp, dq, V0;
  if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
    V0 = Vin(n,k,so,i);
    dqm = V0 - Vin(n,k,som1,i);
    dqp = Vin(n,k,sop1,i) - V0;
  } else if(geometry == Geometry::Spherical) {
    V0 = Vin(n,so,j,i);
    dqm = V0 - Vin(n,som1,j,i);
    dqp = Vin(n,sop1,j,i) - V0;
  }
    dq = (dqp*dqm > ZERO_F ? TWO_F*dqp*dqm/(dqp + dqm) : ZERO_F);
    F = eps*(V0 + sign*0.5*dq*(1.0-sign*eps));
  return(F);
}


KOKKOS_INLINE_FUNCTION int modPositive(int x, int divisor) {
  int m = x % divisor;
  return m + ((m >> 31) & divisor); // equivalent to m + (m < 0 ? divisor : 0);
}


template <typename Phys>
void Fargo::AddVelocityFluid(const real t, Fluid<Phys>* hydro ) {
  idfx::pushRegion("Fargo::AddVelocityFluid");
  const Geometry geometry = data->physics.geometry;
  if(type==userdef) {
    GetFargoVelocity(t);
  }
  IdefixArray1D<real> x1 = data->x[IDIR];
  IdefixArray4D<real> Vc = hydro->Vc;
  IdefixArray2D<real> meanV = this->meanVelocity;
  [[maybe_unused]] FargoType fargoType = type;
  [[maybe_unused]] real sbS = hydro->sbS;
  // advected component: VX2 (y) in cartesian/polar, VX3 (phi) in spherical
  const int Vadv = (geometry == Geometry::Spherical) ? VX3 : VX2;
  if(data->physics.nvar > Vadv) {
    idefix_for("FargoAddVelocity",
                0,data->np_tot[KDIR],
                0,data->np_tot[JDIR],
                0,data->np_tot[IDIR],
                KOKKOS_LAMBDA(int k, int j, int i) {
                  if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
                    if(fargoType == userdef) {
                      Vc(VX2,k,j,i) += meanV(k,i);
                    } else if(fargoType == shearingbox) {
                      Vc(VX2,k,j,i) += sbS*x1(i);
                    }
                  } else if(geometry == Geometry::Spherical) {
                    Vc(VX3,k,j,i) += meanV(j,i);
                  }
                });
  } // if constexpr
  idfx::popRegion();
}

template <typename Phys>
void Fargo::SubstractVelocityFluid(const real t, Fluid<Phys>* hydro) {
  idfx::pushRegion("Fargo::SubstractVelocityFluid");
  const Geometry geometry = data->physics.geometry;
  if(type==userdef) {
    GetFargoVelocity(t);
  }
  IdefixArray1D<real> x1 = data->x[IDIR];
  IdefixArray4D<real> Vc = hydro->Vc;
  [[maybe_unused]] IdefixArray2D<real> meanV = this->meanVelocity;
  [[maybe_unused]] FargoType fargoType = type;
  [[maybe_unused]] real sbS = hydro->sbS;
  // advected component: VX2 (y) in cartesian/polar, VX3 (phi) in spherical
  const int Vadv = (geometry == Geometry::Spherical) ? VX3 : VX2;
  if(data->physics.nvar > Vadv) {
    idefix_for("FargoSubstractVelocity",
              0,data->np_tot[KDIR],
              0,data->np_tot[JDIR],
              0,data->np_tot[IDIR],
              KOKKOS_LAMBDA(int k, int j, int i) {
                if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
                  if(fargoType == userdef) {
                    Vc(VX2,k,j,i) -= meanV(k,i);
                  } else if(fargoType == shearingbox) {
                    Vc(VX2,k,j,i) -= sbS*x1(i);
                  }
                } else if(geometry == Geometry::Spherical) {
                  Vc(VX3,k,j,i) -= meanV(j,i);
                }
              });
    }
  idfx::popRegion();
}

template<typename Phys>
void Fargo::StoreToScratch(Fluid<Phys>* hydro) {
  const int ndim = data->physics.ndim;
  const Geometry geometry = data->physics.geometry;
  IdefixArray4D<real> Uc = hydro->Uc;
  IdefixArray4D<real> scrhUc = this->scrhUc;
  bool haveDomainDecomposition = this->haveDomainDecomposition;
  int maxShift = this->maxShift;

  idefix_for("Fargo:StoreUc",
            0,data->physics.nvar+hydro->nTracer,
            data->beg[KDIR],data->end[KDIR],
            data->beg[JDIR],data->end[JDIR],
            data->beg[IDIR],data->end[IDIR],
            KOKKOS_LAMBDA(int n, int k, int j, int i) {
              if(!haveDomainDecomposition) {
                scrhUc(n,k,j,i) = Uc(n,k,j,i);
              } else {
                if(geometry==Geometry::Polar || geometry==Geometry::Cartesian) {
                  scrhUc(n,k,j+maxShift,i) = Uc(n,k,j,i);
                } else if(geometry == Geometry::Spherical) {
                  scrhUc(n,k+maxShift,j,i) = Uc(n,k,j,i);
                }
              }
            });

  if(data->physics.mhd) {
    #ifdef EVOLVE_VECTOR_POTENTIAL
      // Update Vs to its latest
      hydro->emf->ComputeMagFieldFromA(hydro->Ve,hydro->Vs);
    #endif
    // in MHD mode, we need to copy Vs only when there is domain decomposition, otherwise,
    // we just make a reference (this is already done by init)
    if(haveDomainDecomposition) {
      IdefixArray4D<real> Vs = hydro->Vs;
      IdefixArray4D<real> scrhVs = this->scrhVs;
      idefix_for("Fargo:StoreVs",
              0,ndim,
              data->beg[KDIR],data->end[KDIR]+dirOffset(KDIR,ndim),
              data->beg[JDIR],data->end[JDIR]+dirOffset(JDIR,ndim),
              data->beg[IDIR],data->end[IDIR]+dirOffset(IDIR,ndim),
              KOKKOS_LAMBDA(int n, int k, int j, int i) {
                  if(geometry==Geometry::Polar || geometry==Geometry::Cartesian) {
                    scrhVs(n,k,j+maxShift,i) = Vs(n,k,j,i);
                  } else if(geometry == Geometry::Spherical) {
                    scrhVs(n,k+maxShift,j,i) = Vs(n,k,j,i);
                  }
              });
    }
  }
  #if WITH_MPI
    if(haveDomainDecomposition) {
      this->mpiExchanger.Exchange(scrhUc, scrhVs);
    }
  #endif
}

template<typename Phys>
void Fargo::ShiftFluid(const real t, const real dt, Fluid<Phys>* hydro) {
  idfx::pushRegion("Fargo::ShiftFluid");
  const int ndim = data->physics.ndim;
  const Geometry geometry = data->physics.geometry;

  if(geometry == Geometry::Cylindrical) {
    IDEFIX_ERROR("Fargo is not compatible with cylindrical geometry "
                 "(which is intended to be 2D axisymmetric)");
  } else {
  // Refresh the fargo velocity function
  if(type==userdef) {
    GetFargoVelocity(t);
  }
  if(haveDomainDecomposition && dt>dtMax) {
    std::stringstream message;
    message << "Your dt is too large with your domain decomposition and Fargo." << std::endl
            << "Got dt=" << dt << " and Fargo:dtmax=" << dtMax << "." << std::endl
            << "Try to increase [Fargo]:maxShift to a value larger than "
            << static_cast<int>(ceil(dt/(dtMax/maxShift))) << std::endl;
    IDEFIX_ERROR(message);
  }

  IdefixArray4D<real> Uc = hydro->Uc;
  IdefixArray4D<real> scrh = this->scrhUc;
  IdefixArray2D<real> meanV = this->meanVelocity;
  IdefixArray1D<real> x1 = data->x[IDIR];
  IdefixArray1D<real> x2 = data->x[JDIR];
  IdefixArray1D<real> dx2 = data->dx[JDIR];
  IdefixArray1D<real> dx3 = data->dx[KDIR];
  IdefixArray1D<real> sinx2 = data->sinx2;
  IdefixArray1D<real> sinx2m = data->sinx2m;
  [[maybe_unused]] FargoType fargoType = type;
  [[maybe_unused]] real sbS = hydro->sbS;
  bool haveDomainDecomposition = this->haveDomainDecomposition;
  const bool highOrderFargo = this->highOrderFargo;
  int maxShift = this->maxShift;

  real Lphi;
  int sbeg, send;
  if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
    Lphi = data->mygrid->xend[JDIR] - data->mygrid->xbeg[JDIR];
    sbeg = data->beg[JDIR];
    send = data->end[JDIR];
  } else if(geometry == Geometry::Spherical) {
    Lphi = data->mygrid->xend[KDIR] - data->mygrid->xbeg[KDIR];
    sbeg = data->beg[KDIR];
    send = data->end[KDIR];
  } else {
    Lphi = 1.0;   // Do nothing, but initialize this.
  }

  // move Uc to scratch, and fill the ghost zones if required.
  StoreToScratch(hydro);

  idefix_for("Fargo:ShiftVc",
              0,data->physics.nvar+hydro->nTracer,
              data->beg[KDIR],data->end[KDIR],
              data->beg[JDIR],data->end[JDIR],
              data->beg[IDIR],data->end[IDIR],
              KOKKOS_LAMBDA(int n, int k, int j, int i) {
                real w,dphi;
                int s;
                if(geometry == Geometry::Cartesian) {
                 if(fargoType==userdef) {
                  w = meanV(k,i);
                 } else if(fargoType==shearingbox) {
                  w = sbS*x1(i);
                 }
                 dphi = dx2(j);
                 s = j;
                } else if(geometry == Geometry::Polar) {
                 w = meanV(k,i)/x1(i);
                 dphi = dx2(j);
                 s = j;
                } else if(geometry == Geometry::Spherical) {
                 w = meanV(j,i)/(x1(i)*sinx2(j));
                 dphi = dx3(k);
                 s = k;
                }

                // Compute the offset in phi, modulo the full domain size
                real dL = std::fmod(w*dt, Lphi);

                // Translate this into # of cells
                int m = static_cast<int> (std::floor(dL/dphi+HALF_F));

                // get the remainding shift
                real eps = dL/dphi - m;

                // origin index before the shift
                // Note the trick to get a positive module i%%n = (i%n + n)%n;
                int ds = send-sbeg;

                // so is the "origin" index
                int so;
                if(haveDomainDecomposition) {
                  so = s-m + maxShift;    // maxshift corresponds to the offset between
                                          // the indices in scrh and in Uc
                } else {
                  so = sbeg + modPositive(s-m-sbeg, ds);
                }

                // Define Left and right fluxes
                // Fluxes are defined from slope-limited interpolation
                // Using Van-leer slope limiter (consistently with the main advection scheme)
                real Fl,Fr;

                if(eps>=ZERO_F) {
                  int som1 = so-1;
                  if(!haveDomainDecomposition && som1-sbeg< 0 ) som1 = som1+ds;
                  Fl = (highOrderFargo ? FargoFluxPPM(scrh, n, k, j, i, som1, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry)
                                      : FargoFluxPLM(scrh, n, k, j, i, som1, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry));
                  Fr = (highOrderFargo ? FargoFluxPPM(scrh, n, k, j, i, so, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry)
                                      : FargoFluxPLM(scrh, n, k, j, i, so, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry));
                } else {
                  int sop1 = so+1;
                  if(!haveDomainDecomposition && sop1-sbeg >= ds) sop1 = sop1-ds;
                  Fl = (highOrderFargo ? FargoFluxPPM(scrh, n, k, j, i, so, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry)
                                      : FargoFluxPLM(scrh, n, k, j, i, so, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry));
                  Fr = (highOrderFargo ? FargoFluxPPM(scrh, n, k, j, i, sop1, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry)
                                      : FargoFluxPLM(scrh, n, k, j, i, sop1, ds, sbeg, eps,
                                            haveDomainDecomposition, geometry));
                }

                if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
                  Uc(n,k,s,i) = scrh(n,k,so,i) - (Fr - Fl);
                } else if(geometry == Geometry::Spherical) {
                  Uc(n,s,j,i) = scrh(n,so,j,i) - (Fr - Fl);
                }
              });

  if(data->physics.mhd) {
    IdefixArray4D<real> scrhVs = this->scrhVs;
    IdefixArray3D<real> ex = hydro->emf->Ex1;
    IdefixArray3D<real> ey = hydro->emf->Ex2;
    IdefixArray3D<real> ez = hydro->emf->Ex3;
    IdefixArray1D<real> x1m = data->xl[IDIR];
    IdefixArray1D<real> x2m = data->xl[JDIR];
    IdefixArray1D<real> dmu = data->dmu;
    IdefixArray1D<real> dx1 = data->dx[IDIR];



    // In spherical geometry the shift is along X3, so the relevant EMF is ey
    IdefixArray3D<real> ek = (geometry == Geometry::Spherical) ? ey : ez;

    idefix_for("Fargo:ComputeEk",
      data->beg[KDIR],data->end[KDIR]+dirOffset(KDIR,ndim),
      data->beg[JDIR],data->end[JDIR]+dirOffset(JDIR,ndim),
      data->beg[IDIR],data->end[IDIR]+dirOffset(IDIR,ndim),
      KOKKOS_LAMBDA(int k, int j, int i) {
        real w,dphi;
        int s;
        if(geometry == Geometry::Cartesian) {
          if(fargoType==userdef) {
          w = 0.5*(meanV(k,i-1)+meanV(k,i));
          } else if(fargoType==shearingbox) {
          w = sbS*x1m(i);
          }
          dphi = dx2(j);
          s = j;
        } else if(geometry == Geometry::Polar) {
          w = 0.5*(meanV(k,i-1)+meanV(k,i))/x1m(i);
          dphi = dx2(j);
          s = j;
        } else if(geometry == Geometry::Spherical) {
          w = 0.5*(meanV(j,i-1)/x1(i-1)+meanV(j,i)/x1(i))/sinx2(j);
          dphi = dx3(k);
          s = k;
        }

        // Compute the offset in phi, modulo the full domain size
        real dL = std::fmod(w*dt, Lphi);

        // Translate this into # of cells
        int m = static_cast<int> (std::floor(dL/dphi+HALF_F));

        // get the remainding shift
        real eps = dL/dphi - m;

        // origin index before the shift
        // Note the trick to get a positive module i%%n = (i%n + n)%n;
        int n = send-sbeg;

        // so is the "origin" index
        int so;
        if(haveDomainDecomposition) {
          so = s-m + maxShift;    // maxshift corresponds to the offset between
                                  // the indices in scrh and in Uc
        } else {
          so = sbeg + modPositive(s-m-sbeg,n);
        }

        if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
          if(eps>=ZERO_F) {
            int som1;
            if(haveDomainDecomposition) {
              som1 = so - 1;
            } else {
              som1 = sbeg + modPositive(so-1-sbeg,n);
            }
            ek(k,s,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX1s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX1s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));

          } else {
            ek(k,s,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX1s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX1s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));
          }
          if(m>0) {
            for(int ss = s-m ; ss < s ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ek(k,s,i) += scrhVs(BX1s,k,sc,i);
            }
          } else {
            for(int ss = s ; ss < s-m ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ek(k,s,i) -= scrhVs(BX1s,k,sc,i);
            }
          }
        } else if(geometry == Geometry::Spherical) {
          if(eps>=ZERO_F) {
            int som1;
            if(haveDomainDecomposition) {
              som1 = so - 1;
            } else {
              som1 = sbeg + modPositive(so-1-sbeg,n);
            }
            ek(s,j,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX1s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX1s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));

          } else {
            ek(s,j,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX1s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX1s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));
          }
          if(m>0) {
            for(int ss = s-m ; ss < s ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ek(s,j,i) += scrhVs(BX1s,sc,j,i);
            }
          } else {
            for(int ss = s ; ss < s-m ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ek(s,j,i) -= scrhVs(BX1s,sc,j,i);
            }
          }
        }

        ek(k,j,i) *= dphi;
      });

  if(ndim == 3) {
    // In cartesian and polar coordinates, ei is actually -Ex
    IdefixArray3D<real> ei = ex;

    idefix_for("Fargo:ComputeEi",
      data->beg[KDIR],data->end[KDIR]+dirOffset(KDIR,ndim),
      data->beg[JDIR],data->end[JDIR]+dirOffset(JDIR,ndim),
      data->beg[IDIR],data->end[IDIR]+dirOffset(IDIR,ndim),
      KOKKOS_LAMBDA(int k, int j, int i) {
        real w,dphi;
        int s;
        if(geometry == Geometry::Cartesian) {
          if(fargoType==userdef) {
          w = 0.5*(meanV(k,i)+meanV(k-1,i));
          } else if(fargoType==shearingbox) {
          w = sbS*x1(i);
          }

          dphi = dx2(j);
          s = j;
        } else if(geometry == Geometry::Polar) {
          w = 0.5*(meanV(k-1,i)+meanV(k,i))/x1(i);
          dphi = dx2(j);
          s = j;
        } else if(geometry == Geometry::Spherical) {
          w = 0.5*(meanV(j-1,i)/sinx2(j-1)+meanV(j,i)/sinx2(j))/(x1(i));
          dphi = dx3(k);
          s = k;
        }

        // Compute the offset in phi, modulo the full domain size
        real dL = std::fmod(w*dt, Lphi);

        // Translate this into # of cells
        int m = static_cast<int> (std::floor(dL/dphi+HALF_F));

        // get the remainding shift
        real eps = dL/dphi - m;

        // origin index before the shift
        // Note the trick to get a positive module i%%n = (i%n + n)%n;
        int n = send-sbeg;

        // so is the "origin" index
        int so;
        if(haveDomainDecomposition) {
          so = s-m + maxShift;    // maxshift corresponds to the offset between
                                  // the indices in scrh and in Uc
        } else {
          so = sbeg + modPositive(s-m-sbeg,n);
        }

        // Compute EMF due to the shift via second order reconstruction
        if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
          if(eps>=ZERO_F) {
            int som1;
            if(haveDomainDecomposition) {
              som1 = so - 1;
            } else {
              som1 = sbeg + modPositive(so-1-sbeg,n);
            }
            ei(k,s,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX3s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX3s, k, j, i, som1,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));
          } else {
            ei(k,s,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX3s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX3s, k, j, i, so,
                                  n, sbeg, eps, haveDomainDecomposition, geometry));
          }
          if(m>0) {
            for(int ss = s-m ; ss < s ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ei(k,s,i) += scrhVs(BX3s,k,sc,i);
            }
          } else {
            for(int ss = s ; ss < s-m ; ss++) {
              int sc;
              if(haveDomainDecomposition) {
                sc = ss + maxShift;
              } else {
                sc = sbeg + modPositive(ss-sbeg,n);
              }
              ei(k,s,i) -= scrhVs(BX3s,k,sc,i);
            }
          }
        } else if(geometry == Geometry::Spherical) {
        if(eps>=ZERO_F) {
          int som1;
          if(haveDomainDecomposition) {
            som1 = so - 1;
          } else {
            som1 = sbeg + modPositive(so-1-sbeg,n);
          }
          ei(s,j,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX2s, k, j, i, som1,
                                n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX2s, k, j, i, som1,
                                n, sbeg, eps, haveDomainDecomposition, geometry));
        } else {
          ei(s,j,i) = (highOrderFargo ? FargoFluxPPM(scrhVs, BX2s, k, j, i, so,
                                n, sbeg, eps, haveDomainDecomposition, geometry) : FargoFluxPLM(scrhVs, BX2s, k, j, i, so,
                                n, sbeg, eps, haveDomainDecomposition, geometry));
        }
        if(m>0) {
          for(int ss = s-m ; ss < s ; ss++) {
            int sc;
            if(haveDomainDecomposition) {
              sc = ss + maxShift;
            } else {
              sc = sbeg + modPositive(ss-sbeg,n);
            }
            ei(s,j,i) += scrhVs(BX2s,sc,j,i);
          }
        } else {
          for(int ss = s ; ss < s-m ; ss++) {
            int sc;
            if(haveDomainDecomposition) {
              sc = ss + maxShift;
            } else {
              sc = sbeg + modPositive(ss-sbeg,n);
            }
            ei(s,j,i) -= scrhVs(BX2s,sc,j,i);
          }
        }
        }

        ei(k,j,i) *= dphi;
      });
  }

    // Update field components according to the computed EMFS
    #ifndef EVOLVE_VECTOR_POTENTIAL
      IdefixArray4D<real> Vs = hydro->Vs;
      idefix_for("Fargo::EvolvMagField",
                data->beg[KDIR],data->end[KDIR]+dirOffset(KDIR,ndim),
                data->beg[JDIR],data->end[JDIR]+dirOffset(JDIR,ndim),
                data->beg[IDIR],data->end[IDIR]+dirOffset(IDIR,ndim),
        KOKKOS_LAMBDA (int k, int j, int i) {
    if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
          Vs(BX1s,k,j,i) += -  (ez(k,j+1,i) - ez(k,j,i) ) / dx2(j);

    } else if(geometry == Geometry::Spherical) {
          Vs(BX1s,k,j,i) += -  sinx2(j)*dx2(j)/dmu(j)*(ey(k+1,j,i) - ey(k,j,i) ) / dx3(k);
    }

    if(geometry == Geometry::Cartesian) {
          real vs_add = (ez(k,j,i+1) - ez(k,j,i)) / dx1(i);
          if(ndim == 3)
            vs_add += (ex(k+1,j,i) - ex(k,j,i)) / dx3(k);
          Vs(BX2s,k,j,i) += vs_add;
    } else if(geometry == Geometry::Polar) {
          real vs_add = (x1m(i+1) * ez(k,j,i+1) - x1m(i)*ez(k,j,i)) / dx1(i);
          if(ndim == 3)
            vs_add += x1(i) * (ex(k+1,j,i) - ex(k,j,i)) / dx3(k);
          Vs(BX2s,k,j,i) += vs_add;
    } else if(geometry == Geometry::Spherical) {
        if(ndim == 3)
          Vs(BX2s,k,j,i) += - (ex(k+1,j,i) - ex(k,j,i)) / dx3(k);
    }

    if(ndim == 3) {
      if(geometry == Geometry::Cartesian || geometry == Geometry::Polar) {
        Vs(BX3s,k,j,i) -=  (ex(k,j+1,i) - ex(k,j,i) ) / dx2(j);
      } else if(geometry == Geometry::Spherical) {
        real A1p = x1m(i+1)*x1m(i+1);
        real A1m = x1m(i)*x1m(i);
        real A2m = FABS(sinx2m(j));
        real A2p = FABS(sinx2m(j+1));
        Vs(BX3s,k,j,i) += sinx2(j) * (A1p * ey(k,j,i+1) - A1m * ey(k,j,i))/(x1(i)*dx1(i))
                          + (A2p * ex(k,j+1,i) - A2m * ex(k,j,i))/dx2(j);
      }
    }
      });

    #else // EVOLVE_VECTOR_POTENTIAL
      // evolve field using vector potential
      IdefixArray4D<real> Ve = hydro->Ve;
      idefix_for("Fargo::EvolvMagField",
                data->beg[KDIR],data->end[KDIR]+dirOffset(KDIR,ndim),
                data->beg[JDIR],data->end[JDIR]+dirOffset(JDIR,ndim),
                data->beg[IDIR],data->end[IDIR]+dirOffset(IDIR,ndim),
        KOKKOS_LAMBDA (int k, int j, int i) {
          if(geometry == Geometry::Cartesian) {
            if(ndim == 3)
              Ve(AX1e,k,j,i) += ex(k,j,i);
            Ve(AX3e,k,j,i) += - ez(k,j,i);
          } else if(geometry == Geometry::Polar) {
            if(ndim == 3)
              Ve(AX1e,k,j,i) += x1(i) * ex(k,j,i);
            Ve(AX3e,k,j,i) +=  - x1m(i) * ez(k,j,i);
          } else if(geometry == Geometry::Spherical) {
            if(ndim == 3) {
              Ve(AX1e,k,j,i) += - x1(i) * sinx2m(j) * ex(k,j,i);
              Ve(AX2e,k,j,i) +=   x1m(i) * sinx2(j) * ey(k,j,i);
            }
          }
        });

    #endif // EVOLVE_VECTOR_POTENTIAL
  }
  }
  idfx::popRegion();
}

#endif // DATABLOCK_FARGO_HPP_
