// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/boundary/axis.hpp
//
// Last modified : 08/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023 - 2026)
// - Sébastien Valat <sebastien.valat@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FLUID_BOUNDARY_AXIS_HPP_
#define FLUID_BOUNDARY_AXIS_HPP_

#include <vector>
#include "idefix.hpp"
#include "grid.hpp"
#include "buffer.hpp"

// Forward class hydro declaration
#include "physics.hpp"
template <typename Phys> class Fluid;
template <typename Phys> class ConstrainedTransport;
template <typename Phys> class Boundary;
class DataBlock;

// Whether we use athena++ procedure to regularise BX2s
#define AXIS_BX2S_USE_ATHENA_REGULARISATION

class Axis {
  Physics physics;  ///< runtime physics config

 public:
  template <typename Phys>
  explicit Axis(Boundary<Phys> *);  // Initialisation
  void RegularizeEMFs(IdefixArray3D<real>, IdefixArray3D<real>, IdefixArray3D<real>);
                      // Regularize the EMF sitting on the axis
  void RegularizeCurrent();             // Regularize the currents along the axis
  void EnforceAxisBoundary(int side);   // Enforce the boundary conditions (along X2)
  void RegularizeBX2s();               // Regularize BX2s on the axis
  void ShowConfig();

  // Internal methods
  void SymmetrizeEx1Side(int, IdefixArray3D<real>); // Symmetrize on a specific side
  void RegularizeEx3side(int side, IdefixArray3D<real> ex3); // Regularize Ex3 along the axis
  void RegularizeCurrentSide(int);      // Regularize J along the axis (internal method)
  void FixBx2sAxis(int side);           // Fix BX2s on the axis using the field around it (internal)
  void FixBx2sAxisGhostAverage(int side); //Fix BX2s on the axis using the average of neighbouring
                                          // cell in theta direction (like Athena)
  void ExchangeMPI(int side);           // Function has to be public for GPU, but its technically
                                        // a private function

  bool haveLeftAxis() const { return axisLeft; }  ///< Check if the axis is on the left
  bool haveRightAxis() const { return axisRight; } ///< Check if the axis is on the right

 private:
  bool isTwoPi = false;
  bool axisRight = false;
  bool axisLeft = false;
  bool needMPIExchange = false;
  bool haveMHD = false;
  int nVar;

  enum {faceTop, faceBot};
#ifdef WITH_MPI
  idfx::MPI_Request_1D<real> sendRequest;
  idfx::MPI_Request_1D<real> recvRequest;

  Buffer bufferSend;
  Buffer bufferRecv;

  int bufferSize;

  IdefixArray1D<int>  mapVars;
  int mapNVars{0};

#endif
  void InitMPI();

  idfx::IdefixCommArray1D<real> Ex1Avg;
  idfx::IdefixCommArray2D<real> BAvg;
  bool haveCurrent;
  IdefixArray2D<real> JAvg;
  IdefixArray1D<int> symmetryVc;
  IdefixArray1D<int> symmetryVs;

  IdefixArray4D<real> J;

  IdefixArray4D<real> Vc;
  IdefixArray4D<real> Vs;

  DataBlock *data;
};

#include "constrainedTransport.hpp"

template<typename Phys>
Axis::Axis(Boundary<Phys> *boundary) {
  physics = boundary->fluid->physics;
  const Geometry geometry = physics.geometry;
  Vc = boundary->Vc;
  Vs = boundary->Vs;
  J = boundary->fluid->J;

  data = boundary->data;
  haveMHD = physics.mhd;
  nVar = boundary->nVar;
  haveCurrent = boundary->fluid->haveCurrent;


  if(geometry != Geometry::Spherical) {
    IDEFIX_ERROR("Axis boundary conditions are only designed to handle spherical geometry");
  }


  if(fabs((data->mygrid->xend[KDIR] - data->mygrid->xbeg[KDIR] -2.0*M_PI)) < 1e-10) {
    this->isTwoPi = true;
    #ifdef WITH_MPI
      // Check that there is a domain decomposition in phi
      if(data->mygrid->nproc[KDIR]>1) {
        if(data->mygrid->nproc[KDIR]%2==1) {
          IDEFIX_ERROR("The numbre of processes in the phi direction should"
                        " be even for axis decomposition");
        }
        needMPIExchange = true;
      }
    #endif
  } else {
    this->isTwoPi = false;
  }

  // Check where the axis is lying.
  if(data->lbound[JDIR] == axis) axisLeft = true;
  if(data->rbound[JDIR] == axis) axisRight = true;

  // Init the symmetry array (used to flip the signs of arrays accross the axis)
  symmetryVc = IdefixArray1D<int>("Axis:SymmetryVc",nVar);
  IdefixArray1D<int>::host_mirror_type symmetryVcHost = Kokkos::create_mirror_view(symmetryVc);
  // Init the array
  for (int nv = 0; nv < nVar; nv++) {
    symmetryVcHost(nv) = 1;
    if (nv == VX2)
      symmetryVcHost(nv) = -1;
    if (nv == VX3)
      symmetryVcHost(nv) = -1;
    if (nv == BX2)
      symmetryVcHost(nv) = -1;
    if (nv == BX3)
      symmetryVcHost(nv) = -1;
  }
  Kokkos::deep_copy(symmetryVc, symmetryVcHost);

  if(physics.mhd) {
    symmetryVs = IdefixArray1D<int>("Axis:SymmetryVs",physics.ndim);
    IdefixArray1D<int>::host_mirror_type symmetryVsHost = Kokkos::create_mirror_view(symmetryVs);
    // Init the array
    for(int nv = 0; nv < physics.ndim; nv++) {
      symmetryVsHost(nv) = 1;
      if (nv == BX2s)
        symmetryVsHost(nv) = -1;
      if (nv == BX3s)
        symmetryVsHost(nv) = -1;
    }
    Kokkos::deep_copy(symmetryVs, symmetryVsHost);

    this->Ex1Avg = idfx::IdefixCommArray1D<real>("Axis:Ex1Avg",data->np_tot[IDIR]);
    this->BAvg = idfx::IdefixCommArray2D<real>("Axis:BxAvg",data->np_tot[IDIR],2);
    if(haveCurrent) {
      this->JAvg = IdefixArray2D<real>("Axis:JAvg",data->np_tot[IDIR],3);
    }
  }

  #ifdef WITH_MPI
    if(needMPIExchange) {
      // Make MPI exchange datatypes
      InitMPI();
    }
  #endif
}



#endif // FLUID_BOUNDARY_AXIS_HPP_
