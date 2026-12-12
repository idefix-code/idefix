// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file test/MHD/sphBragViscosity/setup.cpp
//
// Last modified : 10/2023
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#include "idefix.hpp"
#include "setup.hpp"


namespace {
// Custom first-kind cylindrical Bessel function J_n(x) for integer order n
// and real argument x. std::cyl_bessel_j is missing from some standard
// libraries (e.g. macOS libc++), so this test provides its own version.
// Miller's backward recurrence is used: sweeping the three-term recurrence
// J_{k-1} = (2k/x) J_k - J_{k+1} downwards from a large order is stable, and
// normalising with J_0(x) + 2*sum_{k>=1} J_{2k}(x) = 1 gives machine-precision
// accuracy over the radial range of this test's grid.
// Host-only: InitFlow runs on the host copy of the data.
real cyl_bessel_j(int n, real x) {
  // Symmetries: J_{-n}(x) = (-1)^n J_n(x) and J_n(-x) = (-1)^n J_n(x)
  if (n < 0) {
    real j = cyl_bessel_j(-n, x);
    return (n % 2 == 0) ? j : -j;
  }
  if (x < ZERO_F) {
    real j = cyl_bessel_j(n, -x);
    return (n % 2 == 0) ? j : -j;
  }
  if (x == ZERO_F) return (n == 0) ? ONE_F : ZERO_F;

  // Backward recurrence started well above the turning point k ~ x, with
  // J_{M+1} = 0 and an arbitrary J_M: the sweep then converges to a multiple
  // of the true J_k, fixed by the normalisation sum computed along the way.
  const int m = n + static_cast<int>(x) + 40;
  real j_next = ZERO_F;  // J_{k+1}
  real j_cur  = ONE_F;   // J_k
  real norm   = ZERO_F;  // J_0 + 2*J_2 + 2*J_4 + ... (= 1 once normalised)
  real jn     = ZERO_F;  // J_n, captured when the sweep reaches k = n
  for (int k = m; k >= 0; k--) {
    if (k == n) jn = j_cur;
    if (k % 2 == 0) norm += (k == 0) ? j_cur : TWO_F*j_cur;
    const real j_prev = TWO_F*static_cast<real>(k)/x*j_cur - j_next;
    j_next = j_cur;
    j_cur  = j_prev;
  }
  return jn/norm;
}
}  // namespace

real amplitude;
void UserDefBoundary(Hydro *hydro, int dir, BoundarySide side, real t) {
  auto *data = hydro->data;
  IdefixArray4D<real> Vc = data->hydro->Vc;
  IdefixArray4D<real> Vs = data->hydro->Vs;
  IdefixArray1D<real> x1 = data->x[IDIR];
  IdefixArray1D<real> x2 = data->x[JDIR];
  IdefixArray1D<real> x3 = data->x[KDIR];
  IdefixArray1D<real> x1l = data->xl[IDIR];
  if (dir==IDIR) {
    int ibeg, iend, iref;
    if (side == left) {
        ibeg = 0;
        iend = data->beg[IDIR];
        iref = data->beg[IDIR];
    }
    if (side == right) {
        ibeg = data->end[IDIR];
        iend = data->np_tot[IDIR];
        iref = data->end[IDIR] - 1;
    }
    idefix_for("InnerBoundary", 0, data->np_tot[KDIR], 0, data->np_tot[JDIR], ibeg, iend,
          KOKKOS_LAMBDA (int k, int j, int i) {
          Vc(RHO,k,j,i) = 1.;

          Vc(VX1,k,j,i) = -Vc(VX1,k,j,iref);
          Vc(VX2,k,j,i) = ZERO_F;
          Vc(VX3,k,j,i) = ZERO_F;
    });
  }
}

// Initialisation routine. Can be used to allocate
// Arrays or variables which are used later on
Setup::Setup(Input &input, Grid &grid, DataBlock &data, Output &output) {
  // Set the function for userdefboundary
  data.hydro->EnrollUserDefBoundary(&UserDefBoundary);

  amplitude = input.Get<real>("Setup","amplitude",0);
}

// This routine initialize the flow
// Note that data is on the device.
// One can therefore define locally
// a datahost and sync it, if needed
void Setup::InitFlow(DataBlock &data) {
  // Create a host copy
  DataBlockHost d(data);
  real B0 = 1e-5;

  for(int k = 0; k < d.np_tot[KDIR] ; k++) {
    real x3 = d.x[KDIR](k);
    real x3l = d.xl[KDIR](k);
    for(int j = 0; j < d.np_tot[JDIR] ; j++) {
      real x2 = d.x[JDIR](j);
      real x2l = d.xl[JDIR](j);
      for(int i = 0; i < d.np_tot[IDIR] ; i++) {
        real x1=d.x[IDIR](i);
        real x1l=d.xl[IDIR](i);

        d.Vc(RHO,k,j,i) = 1.0;
        d.Vc(VX1,k,j,i) = amplitude*cyl_bessel_j(1, x1)/x1;
//        d.Vc(VX1,k,j,i) = amplitude;
        d.Vc(VX2,k,j,i) = 0.0;
        d.Vc(VX3,k,j,i) = 0.0;

        d.Vs(BX1s,k,j,i) = B0/pow(x1l,2.);
        d.Vs(BX2s,k,j,i) = 0.0;
        d.Vs(BX3s,k,j,i) = 0.0;
      }
    }
  }
  // Send it all, if needed
  d.SyncToDevice();
}
