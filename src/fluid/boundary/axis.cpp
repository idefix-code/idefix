// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/fluid/boundary/axis.cpp
//
// Last modified : 08/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021 - 2025)
// - Marc Van den Bossche <marc.vanden-bossche@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
// - Gaylor Wafflard <gaylor.wafflard@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2024)
// - Clément Robert <clement.robert@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2024)
// - Sébastien Valat <sebastien.valat@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#include <vector>
#include "axis.hpp"
#include "boundary.hpp"

void Axis::ShowConfig() {
  idfx::cout << "Axis: Axis regularisation ENABLED." << std::endl;
  if(isTwoPi) {
    idfx::cout << "Axis: Full 2pi regularisation around the axis." << std::endl;
    if(needMPIExchange) {
      idfx::cout << "Axis: Using MPI exchanges for axis regularisation" << std::endl;
    }
  } else {
    idfx::cout << "Axis: Fractional (2pi/N) regularisation around the axis." << std::endl;
  }
}


void Axis::SymmetrizeEx1Side(int jref, IdefixArray3D<real> Ex1) {
#if DIMENSIONS == 3

  auto Ex1Avg = this->Ex1Avg.deviceView();

  // Deterministic reduction: one thread per i, fixed k loop order

  const int kbeg = data->beg[KDIR];
  const int kend = data->end[KDIR];

  idefix_for("Ex1_SymmetrizeDet", 0, data->np_tot[IDIR],
    KOKKOS_LAMBDA(int i) {
      real sum = ZERO_F;
      real c = ZERO_F;  // Kahan compensation
      for(int k = kbeg; k < kend; k++) {
        real y = Ex1(k, jref, i) - c;
        real t = sum + y;
        c = (t - sum) - y;
        sum = t;
      }
      Ex1Avg(i) = sum;
    });


  if(needMPIExchange) {
    #ifdef WITH_MPI
      Kokkos::fence();
      // sum along all of the processes on the same r
      idfx::MPI_Allreduce(MPI_IN_PLACE, this->Ex1Avg, data->np_tot[IDIR], realMPI,
                    MPI_SUM, data->mygrid->AxisComm);
    #endif
  }

  int ncells=data->mygrid->np_int[KDIR];

  idefix_for("Ex1_Store",0,data->np_tot[KDIR],0,data->np_tot[IDIR],
  KOKKOS_LAMBDA(int k,int i) {
    Ex1(k,jref,i) = Ex1Avg(i)/((real) ncells);
  });

#endif
}

// Ex3 (=Ephi) on the axis is ill-defined. However, the length of cell edges along the phi
// direction is zero on the axis, so this EMF is not relevent when using CT.
// Nevertheless, when using a vector potential formulation, Ex3 on the axis may pile up
// in Ve(AX3e...), leading potentially numerical instabilities in that region.
// Hence, we enforce a regularisation of Ex3 for consistancy.


void Axis::RegularizeEx3side(int jref, IdefixArray3D<real> Ex3) {
  idefix_for("Ex3_Regularise",0,data->np_tot[KDIR],0,data->np_tot[IDIR],
    KOKKOS_LAMBDA(int k,int i) {
      Ex3(k,jref,i) = 0.0;
    });
}


void Axis::RegularizeCurrentSide(int side) {
  // Compute the values of Jx, Jy and Jz that are consistent for all cells touching the axis
  #if DIMENSIONS == 3
    IdefixArray4D<real> J = this->J;
    IdefixArray4D<real> Vs = this->Vs;
    int js = 0;
    int jc = 0;
    int sign = 0;
    if(side == left) {
      js = data->beg[JDIR];
      jc = data->beg[JDIR];
      sign = 1;
    }
    if(side == right) {
      js = data->end[JDIR];
      jc = data->end[JDIR]-1;
      sign = -1;
    }
    auto BAvg = this->Ex1Avg.deviceView();
    auto BAvgComm = this->Ex1Avg;
    IdefixArray1D<real> x1 = data->x[IDIR];
    IdefixArray1D<real> dx3 = data->dx[KDIR];
    IdefixArray1D<real> dx2 = data->dx[JDIR];

    const int kbeg = data->beg[KDIR];
    const int kend = data->end[KDIR];
    idefix_for("Compute_BcirculationDet", 0, data->np_tot[IDIR],
      KOKKOS_LAMBDA(int i) {
      real sum = ZERO_F;
      real c = ZERO_F;  // Kahan compensation
      for(int k = kbeg; k < kend; k++) {
        real term = Vs(BX3s, k, jc, i) * dx3(k);
        real y = term - c;
        real t = sum + y;
        c = (t - sum) - y;
        sum = t;
      }
      BAvg(i) = sum;
    });

    if(needMPIExchange) {
      #ifdef WITH_MPI
        Kokkos::fence();
        // sum along all of the processes on the same r
        MPI_Allreduce(MPI_IN_PLACE, BAvgComm, data->np_tot[IDIR], realMPI,
                      MPI_SUM, data->mygrid->AxisComm);
      #endif
    }

    const int ncells=data->mygrid->np_int[KDIR];

    real deltaPhi = data->mygrid->xend[KDIR] - data->mygrid->xbeg[KDIR];

    // Use the circulation around the pole of Bphi to determine Jr on the pole:
    // 1/2*Delta phi r^2 sin theta^2 Jr = int r sin(theta) Bphi dphi

    idefix_for("fixJ",0,data->np_tot[KDIR],0,data->np_tot[IDIR],
        KOKKOS_LAMBDA(int k,int i) {
          real fact = 2*sign/(deltaPhi*x1(i)*dx2(jc));
          J(IDIR, k,js,i) = BAvg(i)*fact;
        });

  #endif // DIMENSIONS
}

// Average the Emf component along the axis

void Axis::RegularizeEMFs(IdefixArray3D<real> ex,
                          IdefixArray3D<real> ey,
                          IdefixArray3D<real> ez) {
  idfx::pushRegion("Axis::RegularizeEMFs");

  if(this->axisLeft) {
    int jref = data->beg[JDIR];
    SymmetrizeEx1Side(jref, ex);
    RegularizeEx3side(jref, ez);
  }
  if(this->axisRight) {
    int jref = data->end[JDIR];
    SymmetrizeEx1Side(jref, ex);
    RegularizeEx3side(jref, ez);
  }

  idfx::popRegion();
}

// Average the Emf component along the axis

void Axis::RegularizeCurrent() {
  idfx::pushRegion("Axis::RegularizeCurrent");

  if(this->axisLeft) {
    RegularizeCurrentSide(left);
  }
  if(this->axisRight) {
    RegularizeCurrentSide(right);
  }

  idfx::popRegion();
}


void Axis::FixBx2sAxis(int side) {
  // Compute the values of Bx and By that are consistent with BX2 along the axis
  #if DIMENSIONS == 3
    IdefixArray4D<real> Vs = this->Vs;
    auto BAvg = this->BAvg.deviceView();
    IdefixArray1D<real> phi = data->x[KDIR];

    int jin = 0;
    int jout = 0;
    int jaxe = 0;
    int sign = 0;

    if(side == left) {
      jin = data->beg[JDIR];
      jout = jin-1;
      jaxe = jin;
      sign = 1;
    }
    if(side == right) {
      jin = data->end[JDIR]-1;
      jout = jin+1;
      jaxe = jout;
      sign = -1;
    }

    const int kbeg = data->beg[KDIR];
    const int kend = data->end[KDIR];
    idefix_for("BHorizontal_computeDet", 0, data->np_tot[IDIR],
    KOKKOS_LAMBDA(int i) {
      real sumX = ZERO_F;
      real cX   = ZERO_F;  // Kahan compensation for X
      real sumY = ZERO_F;
      real cY   = ZERO_F;  // Kahan compensation for Y

      for(int k = kbeg; k < kend ; k++) {
        real Bthmid  = sign*HALF_F*(Vs(BX2s,k,jaxe-1,i) + Vs(BX2s,k,jaxe+1,i));
        real Bphimid =      HALF_F*(Vs(BX3s,k,jin,i)    + Vs(BX3s,k,jout,i));

        real termX = Bthmid * cos(phi(k)) - Bphimid * sin(phi(k));
        real yX = termX - cX;
        real tX = sumX + yX;
        cX = (tX - sumX) - yX;
        sumX = tX;

        real termY = Bthmid * sin(phi(k)) + Bphimid * cos(phi(k));
        real yY = termY - cY;
        real tY = sumY + yY;
        cY = (tY - sumY) - yY;
        sumY = tY;
      }

      BAvg(i,IDIR) = sumX;
      BAvg(i,JDIR) = sumY;
    });
    if(needMPIExchange) {
      Kokkos::fence();
      #ifdef WITH_MPI
        // sum along all of the processes on the same r
        idfx::MPI_Allreduce(MPI_IN_PLACE, this->BAvg, 2*data->np_tot[IDIR], realMPI,
                      MPI_SUM, data->mygrid->AxisComm);
      #endif
    }
    int ncells=data->mygrid->np_int[KDIR];

    idefix_for("fixBX2s",data->beg[KDIR],data->end[KDIR],0,data->np_tot[IDIR],
        KOKKOS_LAMBDA(int k,int i) {
          real Bx = BAvg(i,IDIR) / ((real) ncells);
          real By = BAvg(i,JDIR) / ((real) ncells);

          Vs(BX2s,k,jaxe,i) = sign*(cos(phi(k))*Bx + sin(phi(k))*By);
        });
  #endif // DIMENSIONS
}


void Axis::FixBx2sAxisGhostAverage(int side) {
  // This uses the same method as Athena (Stone+????) to enforce the BX2 value
  // on the axis :
  // average of BX2s on the left face of the last ghost cell and right face of
  // the first active cell (for the left-side bondary, conversely for the
  // right-side boundary)

  #if DIMENSIONS == 3
    IdefixArray4D<real> Vs = this->Vs;

    int jaxis = 0;

    if(side == left) {
      jaxis = data->beg[JDIR];
    }
    if(side == right) {
      jaxis = data->end[JDIR];
    }

    idefix_for("BHorizontal_averaging",data->beg[KDIR],data->end[KDIR],0,data->np_tot[IDIR],
        KOKKOS_LAMBDA(int k,int i) {
          Vs(BX2s,k,jaxis,i) = HALF_F*(Vs(BX2s,k,jaxis-1,i) + Vs(BX2s,k,jaxis+1,i));
        });
  #endif // DIMENSIONS
}




// enforce the boundary conditions on the ghost zone accross the axis

void Axis::EnforceAxisBoundary(int side) {
  idfx::pushRegion("Axis::EnforceAxisBoundary");
  IdefixArray4D<real> Vc = this->Vc;

  IdefixArray1D<int> sVc = this->symmetryVc;


  int ibeg = 0;
  int iend = data->np_tot[IDIR];
  int jref, jbeg,jend;
  int offset;
  if(side == left) {
    jref = data->beg[JDIR];
    jbeg = 0;
    jend = data->beg[JDIR];
    offset = -1;
  }
  if(side == right) {
    jref = data->end[JDIR]-1;
    jbeg = data->end[JDIR];
    jend = data->np_tot[JDIR];
    offset = 1;
  }

  int kbeg = 0;
  int kend = data->np_tot[KDIR];
  int np_int_k = data->mygrid->np_int[KDIR];
  int nghost_k = data->mygrid->nghost[KDIR];
  if(isTwoPi) {
    if(needMPIExchange) {
      ExchangeMPI(side);
    } else { // no MPI exchange
      idefix_for("BoundaryAxis",0,this->nVar,kbeg,kend,jbeg,jend,ibeg,iend,
              KOKKOS_LAMBDA (int n, int k, int j, int i) {
                int kcomp = nghost_k + (( k - nghost_k + np_int_k/2) % np_int_k);

                Vc(n,k,j,i) = sVc(n)*Vc(n, kcomp, 2*jref-j+offset,i);
              });
    }// MPI Exchange
  } else {  // not 2pi
    idefix_for("BoundaryAxis",0,this->nVar,kbeg,kend,jbeg,jend,ibeg,iend,
            KOKKOS_LAMBDA (int n, int k, int j, int i) {
              // kcomp = k by construction since we're doing a fraction of twopi

              Vc(n,k,j,i) = sVc(n)*Vc(n, k, 2*jref-j+offset,i);
            });
  }

  if(haveMHD) {
    IdefixArray4D<real> Vs = this->Vs;
    IdefixArray1D<int> sVs = this->symmetryVs;

    for(int component=0; component<DIMENSIONS; component++) {
      int ieb,jeb,keb;
      if(component == IDIR)
        ieb=iend+1;
      else
        ieb=iend;
      if(component == JDIR)
        jeb=jend+1;
      else
        jeb=jend;
      if(component == KDIR)
        keb=kend+1;
      else
        keb=kend;
      if(component != JDIR) { // skip normal component
        if(isTwoPi) {
          if(!needMPIExchange) { //no mpi exchange
            idefix_for("BoundaryAxisVs",kbeg,keb,jbeg,jeb,ibeg,ieb,
              KOKKOS_LAMBDA (int k, int j, int i) {
                int kcomp = nghost_k + (( k - nghost_k + np_int_k/2) % np_int_k);
                Vs(component,k,j,i) = sVs(component)*Vs(component,kcomp, 2*jref-j+offset,i);
              }
            );
          } // mpi exchange
        } else { // not 2pi
          idefix_for("BoundaryAxisVs",kbeg,keb,jbeg,jeb,ibeg,ieb,
            KOKKOS_LAMBDA (int k, int j, int i) {
              Vs(component,k,j,i) = sVs(component)*Vs(component,k, 2*jref-j+offset,i);
            }
          );
        }
      }
    }
  }


  idfx::popRegion();
}

// Reconstruct Bx2s taking care of the sides where an axis is lying

void Axis::RegularizeBX2s() {
  [[maybe_unused]] const Physics &physics = this->physics;
  idfx::pushRegion("Axis::RegularizeBX2s");
if( DIMENSIONS >= 2 && physics.mhd) {
  IdefixArray4D<real> Vs = this->Vs;

    // Set BX2s on the axis to the average of the two agacent cells
    // This is required since Bx2s on the axis is not evolved since
    // there is no circulation around it

    int jright = data->end[JDIR];
    int jleft = data->beg[JDIR];
    if(isTwoPi) {
      #ifdef AXIS_BX2S_USE_ATHENA_REGULARISATION
        if(axisLeft) FixBx2sAxisGhostAverage(left);
        if(axisRight) FixBx2sAxisGhostAverage(right);
      #else
        if(axisLeft) FixBx2sAxis(left);
        if(axisRight) FixBx2sAxis(right);
      #endif
    } else {
      bool haveleft = axisLeft;
      bool haveright = axisRight;
      idefix_for("Axis:BoundaryAvg",0,data->np_tot[KDIR],0,data->np_tot[IDIR],
            KOKKOS_LAMBDA (int k, int i) {
              if(haveleft) {
                Vs(BX2s,k,jleft,i) = ZERO_F;
              }
              if(haveright) {
                Vs(BX2s,k,jright,i) = ZERO_F;
              }
            }
          );
    }
}
  idfx::popRegion();
}




void Axis::ExchangeMPI(int side) {
  idfx::pushRegion("Axis::ExchangeMPI");
  #ifdef WITH_MPI
  // Load  the buffers with data
  int offset;
  int ny;
  Buffer bufferSend = this->bufferSend;
  IdefixArray1D<int> map = this->mapVars;
  IdefixArray4D<real> Vc = this->Vc;
  IdefixArray4D<real> Vs = this->Vs;

  //reset pointer
  bufferSend.ResetPointer();

// If MPI Persistent, start receiving even before the buffers are filled

  MPI_Status sendStatus;
  MPI_Status recvStatus;

  double tStart = MPI_Wtime();
  MPI_SAFE_CALL(idfx::MPI_Start(&recvRequest));
  idfx::mpiCallsTimer += MPI_Wtime() - tStart;

  // Coordinates of the ghost region which needs to be transfered
  offset = data->end[JDIR];     // Distance between beginning of left and right ghosts
  ny     = data->nghost[JDIR];

  // Create the base box to be patched by the ops
  BoundingBox baseBox;
  baseBox[IDIR][0] = 0;
  baseBox[IDIR][1] = data->np_tot[IDIR];
  baseBox[JDIR][0] = 0;
  baseBox[JDIR][1] = data->nghost[JDIR];
  baseBox[KDIR][0] = data->beg[KDIR];
  baseBox[KDIR][1] = data->end[KDIR];

  if(side==left) {
    //shift by NY
    BoundingBox sendBoxVc = baseBox;
    sendBoxVc[JDIR][0] += ny;
    sendBoxVc[JDIR][1] += ny;
    bufferSend.Pack(Vc, map, sendBoxVc);

    if (haveMHD) {
      //extend by one the end on idir
      BoundingBox sendBoxVsIdir = sendBoxVc;
      sendBoxVsIdir[IDIR][1] += 1;
      bufferSend.Pack(Vs, IDIR, sendBoxVsIdir);

      //extend by one the end on kdir
      BoundingBox sendBoxVsKdir = sendBoxVc;
      sendBoxVsKdir[KDIR][1] += 1;
      bufferSend.Pack(Vs, KDIR, sendBoxVsKdir);
    } // MHD
  } else if(side==right) {
    //shift by offset - NY (to select the right part)
    BoundingBox sendBoxVc = baseBox;
    sendBoxVc[JDIR][0] += offset - ny;
    sendBoxVc[JDIR][1] += offset - ny;
    bufferSend.Pack(Vc, map, sendBoxVc);

    // Load face-centered field in the buffer
     if (haveMHD) {
      //extend by one the end on idir + take the right part or the mesh on jdir
      BoundingBox sendBoxVsIdir = baseBox;
      sendBoxVsIdir[IDIR][1] += 1;
      sendBoxVsIdir[JDIR][0] += offset - ny;
      sendBoxVsIdir[JDIR][1] += offset - ny;
      bufferSend.Pack(Vs, IDIR, sendBoxVsIdir);

      //extend by one the end on kdir + take the right part or the mesh on jdir
      BoundingBox sendBoxVsKdir = baseBox;
      sendBoxVsKdir[KDIR][1] += 1;
      sendBoxVsKdir[JDIR][0] += offset - ny;
      sendBoxVsKdir[JDIR][1] += offset - ny;
      bufferSend.Pack(Vs, KDIR, sendBoxVsKdir);
    } // MHD
  } // side==right

  Kokkos::fence();

  tStart = MPI_Wtime();
  MPI_SAFE_CALL(idfx::MPI_Start(&sendRequest));
  idfx::MPI_Wait(&recvRequest,&recvStatus);
  idfx::mpiCallsTimer += MPI_Wtime() - tStart;

  // Unpack
  Buffer bufferRecv=this->bufferRecv;
  bufferRecv.ResetPointer();
  auto sVc = this->symmetryVc;

  if(side==left) {
    //unpack Vc
    BoundingBox recvBoxVc = baseBox;
    bufferRecv.UnpackJDirSymetric(Vc, map, sVc, recvBoxVc);

    // Load face-centered field in the buffer
    if (haveMHD) {
      auto sVs = this->symmetryVs;

      //unpack Vs face-centered
      BoundingBox recvBoxVsIdir = baseBox;
      recvBoxVsIdir[IDIR][1] += 1;
      bufferRecv.UnpackJDirSymetric(Vs, IDIR, sVs, recvBoxVsIdir);

      //unpack Vs face-centered
      BoundingBox recvBoxVsKdir = baseBox;
      recvBoxVsKdir[KDIR][1] += 1;
      bufferRecv.UnpackJDirSymetric(Vs, KDIR, sVs, recvBoxVsKdir);
    }
  } else if(side==right) {
    //unpack Vc on right part
    BoundingBox recvBoxVc = baseBox;
    recvBoxVc[JDIR][0] += offset;
    recvBoxVc[JDIR][1] += offset;
    bufferRecv.UnpackJDirSymetric(Vc, map, sVc, recvBoxVc);

    // Load face-centered field in the buffer
    if (haveMHD) {
      auto sVs = this->symmetryVs;

      //unpack Vs face-centered on right part
      BoundingBox recvBoxVsIdir = baseBox;
      recvBoxVsIdir[IDIR][1] += 1;
      recvBoxVsIdir[JDIR][0] += offset;
      recvBoxVsIdir[JDIR][1] += offset;
      bufferRecv.UnpackJDirSymetric(Vs, IDIR, sVs, recvBoxVsIdir);

      //unpack Vs face-centered on right part
      BoundingBox recvBoxVsKdir = baseBox;
      recvBoxVsKdir[KDIR][1] += 1;
      recvBoxVsKdir[JDIR][0] += offset;
      recvBoxVsKdir[JDIR][1] += offset;
      bufferRecv.UnpackJDirSymetric(Vs, KDIR, sVs, recvBoxVsKdir);
    } // MHD
  }

  idfx::MPI_Wait(&sendRequest, &sendStatus);
  idfx::mpiCallsTimer += MPI_Wtime() - tStart;


  #endif  //MPI
  idfx::popRegion();
}


void Axis::InitMPI() {
  idfx::pushRegion("Axis::InitMPI");
  #ifdef WITH_MPI

  ////////////////////////////////////////////////////////////////////////////
  // Init variable mappers
  // The variable mapper list all of the variable which are exchanged in MPI boundary calls
  // This is required since we skip some of the variables in Vc to limit the amount of data
  // being exchanged
  if (haveMHD) {
    this->mapNVars = this->nVar - DIMENSIONS; // We don't send B components (already in Vs)
  } else {
    this->mapNVars = this->nVar;
  }

  std::vector<int> mapVars;
  // Init the list of variables we will exchange in MPI routines
  int ntarget = 0;
  for(int n = 0 ; n < mapNVars ; n++) {
    mapVars.push_back(ntarget);
    ntarget++;
    if (haveMHD) {
      // Skip centered field components if they are also defined in Vs
      #if DIMENSIONS >= 1
        if(ntarget==BX1) ntarget++;
      #endif
      #if DIMENSIONS >= 2
        if(ntarget==BX2) ntarget++;
      #endif
      #if DIMENSIONS == 3
        if(ntarget==BX3) ntarget++;
      #endif
    } // MHD
  }

  this->mapVars = idfx::ConvertVectorToIdefixArray(mapVars);

  this->bufferSize = data->np_tot[IDIR] * data->nghost[JDIR] * data->np_int[KDIR] * mapNVars;
  if (haveMHD) {
    // IDIR
    bufferSize += (data->np_tot[IDIR]+1) * data->nghost[JDIR] * data->np_int[KDIR];
    #if DIMENSIONS==3
    bufferSize += data->np_tot[IDIR] * data->nghost[JDIR] * (data->np_int[KDIR]+1);
    #endif  // DIMENSIONS
  }

  //build buffers
  this->bufferRecv = Buffer(bufferSize);
  this->bufferSend = Buffer(bufferSize);

  // init persistent communications
  // We receive from procRecv, and we send to procSend
  int procSend, procRecv;

  // We receive from procRecv, and we send to procSend, send to the right. Shift by half the domain
  MPI_SAFE_CALL(MPI_Cart_shift(data->mygrid->AxisComm,0,data->mygrid->nproc[KDIR]/2,
                               &procRecv,&procSend ));

  MPI_SAFE_CALL(idfx::MPI_Send_init(bufferSend.commView(), bufferSend.Size(),
                realMPI, procSend, 650, data->mygrid->AxisComm, &sendRequest));

  MPI_SAFE_CALL(idfx::MPI_Recv_init(bufferRecv.commView(), bufferRecv.Size(),
                realMPI, procRecv, 650, data->mygrid->AxisComm, &recvRequest));

  #endif
  idfx::popRegion();
}
