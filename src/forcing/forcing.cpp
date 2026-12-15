// ***********************************************************************************
// Idefix MHD astrophysical code
// Copyright(C) Geoffroy R. J. Lesur <geoffroy.lesur@univ-grenoble-alpes.fr>
// and other code contributors
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#include <array>
#include <limits>
#include <string>
#include <vector>

#include "forcing.hpp"
#include "dataBlock.hpp"
#include "dataBlockHost.hpp"
#include "dump.hpp"
#include "input.hpp"

namespace {
// Build a forcing-mode name such as "I1-23" without relying on <format>,
// which is not available in every compiler supported by Idefix (e.g. GCC 11).
std::string MakeModeName(char comp, int nx, int ny, int nz) {
  return std::string(1, comp) + std::to_string(nx) + std::to_string(ny)
         + std::to_string(nz);
}
}  // namespace

Forcing::Forcing(Input &input, DataBlock *datain) {
  idfx::pushRegion("Forcing::Forcing");
  this->data = datain;
  // Runtime physics configuration (replaces the former GEOMETRY/DIMENSIONS/
  // COMPONENTS/ISOTHERMAL compile-time macros, which are gone from src/)
  const Physics &physics = data->physics;
  this->seed = input.GetOrSet<int>("Forcing", "seed", 0, 0);

  this->write = input.GetOrSet<int>("Forcing", "write", 0, 0);
  this->folder = input.GetOrSet<std::string>("Output", "folder", 0, "output");

  this->stillHaveForcing = true;
  this->stopTime = input.GetOrSet<real>("Forcing", "stoptime", 0,
                                        std::numeric_limits<real>::infinity());

  this->nForcingModes = 0;

  this->kmin = -1.;
  this->kmax = -1.;
  this->ellmin = -1;
  this->ellmax = -1;
  this->mmin = -1;
  this->mmax = -1;
  this->haveSolenoidalForcing = false;

  this->xbeg = data->mygrid->xbeg[IDIR];
  this->xend = data->mygrid->xend[IDIR];
  this->ybeg = data->mygrid->xbeg[JDIR];
  this->yend = data->mygrid->xend[JDIR];
  this->zbeg = data->mygrid->xbeg[KDIR];
  this->zend = data->mygrid->xend[KDIR];

  this->kx0 = 2.*M_PI/(xend - xbeg);
  this->ky0 = 2.*M_PI/(yend - ybeg);
  this->kz0 = 2.*M_PI/(zend - zbeg);

  if (input.CheckEntry("Forcing", "iso3D")>=0) {
    this->forcingType = iso3D;
    if(physics.geometry != Geometry::Cartesian) {
      IDEFIX_ERROR("You cannot have 3D isotropic forcing in another geometry than Cartesian");
    }
    // COMPONENTS is fixed to 3 since the runtime-physics rework: only the
    // active dimension count can be too small here.
    if(physics.ndim < 3) {
      IDEFIX_ERROR("You cannot have 3D isotropic forcing with less than 3 dimensions.");
    }

    this->kmin = input.Get<real>("Forcing", "iso3D", 0);
    this->kmax = input.Get<real>("Forcing", "iso3D", 1);

    std::vector<std::array<real,3>> k3Disovec;

    int nxmax = kmax/kx0 + 1;
    int nymax = kmax/ky0 + 1;
    int nzmax = kmax/kz0 + 1;
    for (int nx=1; nx<nxmax; nx++) {
      for (int ny=1; ny<nymax; ny++) {
        for (int nz=1; nz<nzmax; nz++) {
          real kx = kx0*nx;
          real ky = ky0*ny;
          real kz = kz0*nz;
          real k_2 = kx*kx + ky*ky + kz*kz;
          if (k_2 >= kmin*kmin && k_2 <= kmax*kmax) {
            nForcingModes++;
            k3Disovec.push_back({kx, ky, kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', nx, ny, nz),
                                   MakeModeName('J', nx, ny, nz),
                                   MakeModeName('K', nx, ny, nz)});
            }
            nForcingModes++;
            k3Disovec.push_back({kx, -ky, kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', nx, -ny, nz),
                                   MakeModeName('J', nx, -ny, nz),
                                   MakeModeName('K', nx, -ny, nz)});
            }
            nForcingModes++;
            k3Disovec.push_back({kx, ky, -kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', nx, ny, -nz),
                                   MakeModeName('J', nx, ny, -nz),
                                   MakeModeName('K', nx, ny, -nz)});
            }
            nForcingModes++;
            k3Disovec.push_back({kx, -ky, -kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', nx, -ny, -nz),
                                   MakeModeName('J', nx, -ny, -nz),
                                   MakeModeName('K', nx, -ny, -nz)});
            }
          }
        }
      }
    }
    k3DisoHost = IdefixHostArray2D<real>("k3DisoHost", nForcingModes, 3);
    k3Diso = IdefixArray2D<real>("k3Diso", nForcingModes, 3);
    for (int l=0; l<nForcingModes; l++) {
      k3DisoHost(l,0) = k3Disovec[l][0];
      k3DisoHost(l,1) = k3Disovec[l][1];
      k3DisoHost(l,2) = k3Disovec[l][2];
    }
    Kokkos::deep_copy(k3Diso, k3DisoHost);
  } else if (input.CheckEntry("Forcing", "iso2D")>=0) {
    this->forcingType = iso2D;
    this->normal2DisoStr = input.Get<std::string>("Forcing", "iso2D", 0);
    if (this->normal2DisoStr == "IDIR") {
      this->normal2Diso = IDIR;
    } else if (this->normal2DisoStr == "JDIR") {
      this->normal2Diso = JDIR;
    } else if (this->normal2DisoStr == "KDIR") {
      this->normal2Diso = KDIR;
    } else {
      IDEFIX_ERROR("The normal component for 2D isotropic forcing cannot not be "
                   "something else than IDIR, JDIR or KDIR");
    }
    if(physics.ndim < 2) {
      IDEFIX_ERROR("You cannot have 2D isotropic forcing with less than 2 dimensions.");
    }
    if(physics.geometry == Geometry::Spherical) {
      if (this->normal2DisoStr == "JDIR" || this->normal2DisoStr == "KDIR") {
        IDEFIX_ERROR("Comparing radial with angular wavenumbers is somewhat shady.");
      }
    }

    this->kmin = input.Get<real>("Forcing", "iso2D", 1);
    this->kmax = input.Get<real>("Forcing", "iso2D", 2);

    std::vector<std::array<real,3>> k2Disovec;

    kx0 = (this->normal2Diso==IDIR) ? ZERO_F : kx0;
    ky0 = (this->normal2Diso==JDIR) ? ZERO_F : ky0;
    kz0 = (this->normal2Diso==KDIR) ? ZERO_F : kz0;
    int nxmax = (this->normal2Diso==IDIR) ? 1 : kmax/kx0 + 1;
    int nymax = (this->normal2Diso==JDIR) ? 1 : kmax/ky0 + 1;
    int nzmax = (this->normal2Diso==KDIR) ? 1 : kmax/kz0 + 1;
    int xsign, ysign, zsign;
    if (this->normal2Diso==IDIR) {
      xsign = 0;
      ysign = 1;
      zsign = -1;
    } else if (this->normal2Diso==JDIR) {
      xsign = 1;
      ysign = 0;
      zsign = -1;
    } else {
      xsign = 1;
      ysign = -1;
      zsign = 0;
    }
    for (int nx=0; nx<nxmax; nx++) {
      for (int ny=0; ny<nymax; ny++) {
        for (int nz=0; nz<nzmax; nz++) {
          real kx = kx0*nx;
          real ky = ky0*ny;
          real kz = kz0*nz;
          real k_2 = kx*kx + ky*ky + kz*kz;
          if (k_2 >= kmin*kmin && k_2 <= kmax*kmax) {
            nForcingModes++;
            k2Disovec.push_back({kx, ky, kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', nx, ny, nz),
                                   MakeModeName('J', nx, ny, nz),
                                   MakeModeName('K', nx, ny, nz)});
            }
            nForcingModes++;
            k2Disovec.push_back({xsign*kx, ysign*ky, zsign*kz});
            if (this->write) {
              modeNames.push_back({MakeModeName('I', xsign*nx, ysign*ny, zsign*nz),
                                   MakeModeName('J', xsign*nx, ysign*ny, zsign*nz),
                                   MakeModeName('K', xsign*nx, ysign*ny, zsign*nz)});
            }
          }
        }
      }
    }
    k2DisoHost = IdefixHostArray2D<real>("k2DisoHost", nForcingModes, 3);
    k2Diso = IdefixArray2D<real>("k2Diso", nForcingModes, 3);
    for (int l=0; l<nForcingModes; l++) {
      k2DisoHost(l,0) = k2Disovec[l][0];
      k2DisoHost(l,1) = k2Disovec[l][1];
      k2DisoHost(l,2) = k2Disovec[l][2];
    }
    Kokkos::deep_copy(k2Diso, k2DisoHost);
  }

  if (input.CheckEntry("Forcing", "solenoidal")>=0) {
    if(physics.geometry == Geometry::Polar || physics.geometry == Geometry::Cylindrical) {
      IDEFIX_ERROR("Cannot have solenoidal forcing in polar in cylindrical geometry.");
    }
    this->haveSolenoidalForcing = true;
  }

  // Allocate required arrays. The forcing term is an alias of pristine or
  // solenoidal, so it does not need its own storage. The solenoidal field is
  // only needed when the forcing is projected.
  this->pristineForcingTerm = IdefixArray4D<real>("pristineForcingTerm", 3,
                              data->np_tot[KDIR], data->np_tot[JDIR], data->np_tot[IDIR]);
  this->forcingTerm = this->pristineForcingTerm;
  if (this->haveSolenoidalForcing) {
    this->solenoidalForcingTerm = IdefixArray4D<real>("solenoidalForcingTerm", 3,
                                data->np_tot[KDIR], data->np_tot[JDIR], data->np_tot[IDIR]);
  }

  // Separable phase factors: exp(i k.x) is rebuilt from three 1D tables,
  // which replaces the former nModes x (k,j,i) complex arrays.
  if (this->nForcingModes > 0) {
    this->phaseIDir = IdefixArray2D<Kokkos::complex<real>>("phaseIDir",
                                data->np_tot[IDIR], nForcingModes);
    this->phaseJDir = IdefixArray2D<Kokkos::complex<real>>("phaseJDir",
                                data->np_tot[JDIR], nForcingModes);
    this->phaseKDir = IdefixArray2D<Kokkos::complex<real>>("phaseKDir",
                                data->np_tot[KDIR], nForcingModes);
  }

  this->means = IdefixArray2D<real>("means", nForcingModes, 3);
  this->tcorrs = IdefixArray2D<real>("tcorrs", nForcingModes, 3);
  this->epsilons = IdefixArray2D<real>("epsilons", nForcingModes, 3);

  this->hostMeans = IdefixHostArray2D<real>("hostMeans", nForcingModes, 3);
  this->hostTcorrs = IdefixHostArray2D<real>("hostTcorrs", nForcingModes, 3);
  this->hostEpsilons = IdefixHostArray2D<real>("hostEpsilons", nForcingModes, 3);
  this->machNumber = input.GetOrSet<real>("Forcing", "mach", 0, -1.);
  if (this->machNumber >= 0) {  // in this case they will be reset later
    tcorr = 1.;
    epsilon = -1.;
  } else {
    tcorr = input.Get<real>("Forcing", "t_corr", 0);
    epsilon = input.Get<real>("Forcing", "epsilon", 0);
  }
  if(physics.isothermal) {
    this->cs = input.Get<real>("Hydro", "csiso", 1);
  }

  this->oUprocesses.InitProcesses(this->folder, this->seed, this->nForcingModes, this->modeNames);

  // The complete forcing state is stored in the restart dump as replicated
  // 2D fields (identical on every rank), so that a restart is bit-exact
  // (see agent/adr/0002). Registration happens here, in the constructor, which
  // runs before the dump is read on restart: a restored state is therefore
  // never overwritten by re-initialisation.
  data->dump->RegisterVariable(this->oUprocesses.ouValues, "ouValues");
  data->dump->RegisterVariable(this->oUprocesses.rng.state(), "ouRngState");
  data->dump->RegisterVariable(this->oUprocesses.means, "ouMeans");
  data->dump->RegisterVariable(this->oUprocesses.tcorrs, "ouTcorrs");
  data->dump->RegisterVariable(this->oUprocesses.epsilons, "ouEpsilons");

  // Initialise the forcing modes from the constructor for the same reason.
  // InitForcingModes() is called as a separate member function because kernels
  // cannot be launched from a constructor body under nvcc.
  InitForcingModes();
  idfx::popRegion();
}

void Forcing::ShowConfig() {
  idfx::cout << "Forcing: ENABLED with seed " << seed << "." << std::endl;
  if (stopTime < std::numeric_limits<double>::infinity()) {
    idfx::cout << "Forcing: will be stopped at t=" << stopTime << " ." << std::endl;
  }
  switch (forcingType) {
    case ForcingType::iso3D:
      idfx::cout << "Forcing: 3D isotropic." << std::endl;
      idfx::cout << "Forcing: kmin=" << kmin << " and kmax=" << kmax << " ." << std::endl;
      idfx::cout << "Forcing: There are " << nForcingModes << " different forcing modes."
                << std::endl;
      if (haveSolenoidalForcing) idfx::cout << "Forcing: solenoidal." << std::endl;
      break;
    case ForcingType::iso2D:
      idfx::cout << "Forcing: 2D isotropic with normal " << normal2DisoStr << "." << std::endl;
      idfx::cout << "Forcing: kmin=" << kmin << " and kmax=" << kmax << " ." << std::endl;
      idfx::cout << "Forcing: There are " << nForcingModes << " different forcing modes."
                << std::endl;
      if (haveSolenoidalForcing) idfx::cout << "Forcing: solenoidal." << std::endl;
      break;
  }

  if (machNumber >= ZERO_F) {
    idfx::cout << "Forcing: Mach number=" << machNumber << " ." << std::endl;
  } else {
    idfx::cout << "Forcing: epsilon=" << epsilon << " and tcorr=" << tcorr << " ." << std::endl;
  }
}

void Forcing::InitForcingParameters() {
  idfx::pushRegion("Forcing::InitForcingParameters");

  if (this->machNumber >= 0) {
    real kf = HALF_F*(kmin+kmax);
    if(data->physics.haveEnergy) {
      ComputeAverageSoundSpeed();
    }
    this->epsilon = pow(this->machNumber*cs, 3.)*kf/(2.*M_PI);
    this->tcorr = 2.*M_PI/(this->machNumber*cs*kf);
  }
  for (int l=0; l<nForcingModes; l++) {
    for (int dir=IDIR; dir<3; dir++) {
      this->hostMeans(l,dir) = ZERO_F;
      this->hostTcorrs(l,dir) = tcorr;
      this->hostEpsilons(l,dir) = epsilon;
    }
  }
  Kokkos::deep_copy(this->means, this->hostMeans);
  Kokkos::deep_copy(this->tcorrs, this->hostTcorrs);
  Kokkos::deep_copy(this->epsilons, this->hostEpsilons);
  this->oUprocesses.SetProcesses(this->means, this->tcorrs, this->epsilons);

  idfx::popRegion();
}

void Forcing::InitForcingModes() {
  idfx::pushRegion("Forcing::InitForcingModes");

  if (this->nForcingModes == 0) {
    idfx::popRegion();
    return;
  }

  IdefixArray2D<Kokkos::complex<real>> phaseIDir = this->phaseIDir;
  IdefixArray2D<Kokkos::complex<real>> phaseJDir = this->phaseJDir;
  IdefixArray2D<Kokkos::complex<real>> phaseKDir = this->phaseKDir;
  IdefixArray1D<real> x1 = data->x[IDIR];
  IdefixArray1D<real> x2 = data->x[JDIR];
  IdefixArray1D<real> x3 = data->x[KDIR];
  IdefixArray2D<real> kiso = (this->forcingType == iso3D) ? this->k3Diso : this->k2Diso;
  Kokkos::complex<real> unit_j(0., 1.);
  int nForcingModes = this->nForcingModes;

  // Store only the separable 1D phase factors; the full exp(i k.x) is rebuilt
  // on the fly in ComputePristineForcing.
  idefix_for("phaseIDir", 0, data->np_tot[IDIR], 0, nForcingModes,
             KOKKOS_LAMBDA (int i, int l) {
               phaseIDir(i,l) = exp(unit_j * kiso(l, IDIR) * x1(i));
  });
  idefix_for("phaseJDir", 0, data->np_tot[JDIR], 0, nForcingModes,
             KOKKOS_LAMBDA (int j, int l) {
               phaseJDir(j,l) = exp(unit_j * kiso(l, JDIR) * x2(j));
  });
  idefix_for("phaseKDir", 0, data->np_tot[KDIR], 0, nForcingModes,
             KOKKOS_LAMBDA (int k, int l) {
               phaseKDir(k,l) = exp(unit_j * kiso(l, KDIR) * x3(k));
  });

  idfx::popRegion();
}

// This function compute the required forcing field
void Forcing::ComputeForcing(real dt) {
  idfx::pushRegion("Forcing::ComputeForcing");

  ResetForcingTerms();
  if (haveSolenoidalForcing) {
    ComputePristineForcing(dt);
    ComputeSolenoidalForcing(dt);
    forcingTerm = solenoidalForcingTerm;
  } else {
    ComputePristineForcing(dt);
    forcingTerm = pristineForcingTerm;
  }
  oUprocesses.UpdateProcessesValues(dt);
  idfx::popRegion();
}

// This function compute the pristine forcing field
void Forcing::ComputePristineForcing(real dt) {
  idfx::pushRegion("Forcing::ComputePristineForcing");

  IdefixArray2D<Kokkos::complex<real>> phaseIDir = this->phaseIDir;
  IdefixArray2D<Kokkos::complex<real>> phaseJDir = this->phaseJDir;
  IdefixArray2D<Kokkos::complex<real>> phaseKDir = this->phaseKDir;
  IdefixArray4D<real> pristineForcingTerm = this->pristineForcingTerm;
  IdefixArray2D<Kokkos::complex<real>> ouValues = this->oUprocesses.ouValues;
  int nForcingModes = this->nForcingModes;
  idefix_for("ComputePristineForcing", 0, data->np_tot[KDIR],
             0, data->np_tot[JDIR], 0, data->np_tot[IDIR],
             KOKKOS_LAMBDA (int k, int j, int i) {
                 Kokkos::complex<real> forcingX1 = 0.;
                 Kokkos::complex<real> forcingX2 = 0.;
                 Kokkos::complex<real> forcingX3 = 0.;
                 for (int l=0; l<nForcingModes; l++) {
                   // exp(i k.x) rebuilt from the three separable phase factors.
                   Kokkos::complex<real> phase = phaseIDir(i,l)*phaseJDir(j,l)*phaseKDir(k,l);
                   EXPAND( forcingX1 += ouValues(l,IDIR)*phase; ,
                           forcingX2 += ouValues(l,JDIR)*phase; ,
                           forcingX3 += ouValues(l,KDIR)*phase; )
                 }
                 pristineForcingTerm(IDIR,k,j,i) += forcingX1.real();
                 pristineForcingTerm(JDIR,k,j,i) += forcingX2.real();
                 pristineForcingTerm(KDIR,k,j,i) += forcingX3.real();
  });

  idfx::popRegion();
}

// This function compute the solenoidal part of the forcing field
void Forcing::ComputeSolenoidalForcing(real dt) {
  idfx::pushRegion("Forcing::ComputeSolenoidalForcing");

  IdefixArray4D<real> pristineForcingTerm = this->pristineForcingTerm;
  IdefixArray4D<real> solenoidalForcingTerm = this->solenoidalForcingTerm;

  IdefixArray1D<real> dx1 = data->dx[IDIR];
  IdefixArray1D<real> dx2 = data->dx[JDIR];
  IdefixArray1D<real> dx3 = data->dx[KDIR];

  real kmean = HALF_F*(kmax + kmin);
  // physics is a trivially-copyable POD: capturing it by value in the lambda
  // below is the supported way to branch on geometry/ndim inside kernels
  Physics physics = data->physics;
  idefix_for("ComputeSolenoidalForcing", 1, data->np_tot[KDIR] - 1,
             1, data->np_tot[JDIR] - 1, 1, data->np_tot[IDIR] - 1,
             KOKKOS_LAMBDA (int k, int j, int i) {
               if(physics.geometry == Geometry::Cartesian) {
                 if(physics.ndim == 3) {
                   solenoidalForcingTerm(IDIR,k,j,i) =
                       + 1/dx2(j) * (pristineForcingTerm(KDIR,k,j+1,i)
                                     - pristineForcingTerm(KDIR,k,j-1,i))
                       - 1/dx3(k) * (pristineForcingTerm(JDIR,k+1,j,i)
                                     - pristineForcingTerm(JDIR,k-1,j,i));
                 } else if(physics.ndim == 2) {
                   // 2D curl: only the in-plane derivative contributes
                   solenoidalForcingTerm(IDIR,k,j,i) =
                       + 1/dx2(j) * (pristineForcingTerm(KDIR,k,j+1,i)
                                     - pristineForcingTerm(KDIR,k,j-1,i));
                 }
                 if(physics.ndim >= 2) {
                   solenoidalForcingTerm(JDIR,k,j,i) =
                       - 1/dx1(i) * (pristineForcingTerm(KDIR,k,j,i+1)
                                     - pristineForcingTerm(KDIR,k,j,i-1));
                   if(physics.ndim == 3) {
                     solenoidalForcingTerm(JDIR,k,j,i) +=
                         + 1/dx3(k) * (pristineForcingTerm(IDIR,k+1,j,i)
                                       - pristineForcingTerm(IDIR,k-1,j,i));
                   }
                 }
                 if(physics.ndim == 3) {
                   solenoidalForcingTerm(KDIR,k,j,i) =
                       1/dx1(i) * (pristineForcingTerm(JDIR,k,j,i+1)
                                   - pristineForcingTerm(JDIR,k,j,i-1))
                       - 1/dx2(j) * (pristineForcingTerm(IDIR,k,j+1,i)
                                     - pristineForcingTerm(IDIR,k,j-1,i));
                 }
               }

               solenoidalForcingTerm(IDIR,k,j,i) /= 2.*kmean;
               solenoidalForcingTerm(JDIR,k,j,i) /= 2.*kmean;
               solenoidalForcingTerm(KDIR,k,j,i) /= 2.*kmean;
  });

  idfx::popRegion();
}

void Forcing::ComputeAverageSoundSpeed() {
  idfx::pushRegion("Forcing::ComputeAverageSoundSpeed");
  this->cs = 1.;

  DataBlockHost d(*this->data);
  d.SyncFromDevice();
  IdefixHostArray4D<real> Vc = d.Vc;

  const Geometry geometry = this->data->physics.geometry;
  if(geometry == Geometry::Cartesian || geometry == Geometry::Spherical) {
    real currentCs = ZERO_F;
    real currentVol = ZERO_F;
    if(geometry == Geometry::Cartesian) {
      for (int i = d.beg[IDIR]; i < d.end[IDIR]; i++) {
        for (int j = d.beg[JDIR]; j < d.end[JDIR]; j++) {
          for (int k = d.beg[KDIR]; k < d.end[KDIR]; k++) {
            currentCs += sqrt(d.Vc(PRS,k,j,i)/d.Vc(RHO,k,j,i));
            currentVol += d.dV(k,j,i);
          }
        }
      }
    } else {  // Geometry::Spherical
      for (int i = d.beg[IDIR]; i < d.end[IDIR]; i++) {
        for (int j = d.beg[JDIR]; j < d.end[JDIR]; j++) {
          for (int k = d.beg[KDIR]; k < d.end[KDIR]; k++) {
            currentCs += d.dV(k,j,i)*sqrt(d.Vc(PRS,k,j,i)/d.Vc(RHO,k,j,i));
            currentVol += d.dV(k,j,i);
          }
        }
      }
    }
    #ifdef WITH_MPI
      MPI_Allreduce(MPI_IN_PLACE, &currentCs, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
      MPI_Allreduce(MPI_IN_PLACE, &currentVol, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
    this->cs = currentCs/currentVol;
  }
  idfx::popRegion();
}

// Fill the forcing term with zeros
void Forcing::ResetForcingTerms() {
  idfx::pushRegion("Forcing::ResetForcingTerms");

  // forcingTerm is an alias of pristineForcingTerm or solenoidalForcingTerm,
  // so it does not need to be zeroed separately. The solenoidal field is only
  // allocated (and only used) when the forcing is projected.
  Kokkos::deep_copy(this->pristineForcingTerm, 0);
  if (this->haveSolenoidalForcing) {
    Kokkos::deep_copy(this->solenoidalForcingTerm, 0);
  }

  idfx::popRegion();
}
