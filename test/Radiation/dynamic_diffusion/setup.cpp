// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file test/Radiation/dynamic_diffusion/setup.cpp
//
// Last modified : 10/2026
//
// Copyright(C) by :
// - Nicolas Scepi <nicolas.scepi@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
// and other code contributors
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#include "idefix.hpp"
#include "setup.hpp"

real T0Glob;
real T1Glob;
real muGlob;
real rho0Glob;
real wGlob;
real E0Glob;
real v0Glob;

// Default constructor
// Initialisation routine. Can be used to allocate
// Arrays or variables which are used later on
Setup::Setup(Input &input, Grid &grid, DataBlock &data, Output &output)
{
  T0Glob = input.Get<real>("Setup","T0",0);
  T1Glob = input.Get<real>("Setup","T1",0);
  wGlob = input.Get<real>("Setup","w",0);
  rho0Glob = input.Get<real>("Setup","rho0",0);
  E0Glob = input.Get<real>("Setup","E0",0);
  v0Glob = input.Get<real>("Setup","v0",0);
  muGlob = input.Get<real>("Hydro","mu",0);
}

// This routine initialize the flow
// Note that data is on the device.
// One can therefore define locally
// a datahost and sync it, if needed
void Setup::InitFlow(DataBlock &data) {
  // Create a host copy
  DataBlockHost d(data);
  real mu = muGlob;
  real T0 = T0Glob;
  real T1 = T1Glob;
  real rho0 = rho0Glob;
  real w = wGlob;
  real r2,T;
  real v0 = v0Glob;

  for(int k = 0; k < d.np_tot[KDIR] ; k++) {
    for(int j = 0; j < d.np_tot[JDIR] ; j++) {
      for(int i = 0; i < d.np_tot[IDIR] ; i++) {
        if (d.physics.geometry == Geometry::Cartesian){
          r2 = EXPAND(d.x[IDIR](i)*d.x[IDIR](i),+d.x[JDIR](j)*d.x[JDIR](j),+d.x[KDIR](k)*d.x[KDIR](k));
        } else if (d.physics.geometry == Geometry::Spherical) {
          r2 = d.x[IDIR](i)*d.x[IDIR](i);
        }
        r2 *= idfx::units.GetLength()*idfx::units.GetLength();

        T = T0+(T1-T0)*std::exp(-r2/(2.*w*w));
        d.Vc(RHO,k,j,i) = (rho0*T0/T + idfx::units.ar*mu*idfx::units.m_p/(3.*idfx::units.k_B)*(std::pow(T0,4)/T-std::pow(T,3)))/idfx::units.GetDensity();
        d.Vc(PRS,k,j,i) = d.Vc(RHO,k,j,i)*T/(idfx::units.GetKelvin()*mu);
        EXPAND( d.Vc(VX1,k,j,i) = v0/idfx::units.GetVelocity();,
                d.Vc(VX2,k,j,i) = ZERO_F;,
                d.Vc(VX3,k,j,i) = ZERO_F;)
        d.RadVc[0](ER,k,j,i) = idfx::units.ar*std::pow(T,4)/idfx::units.GetEnergy();
        EXPAND(d.RadVc[0](FR1,k,j,i) = 0.;,
                d.RadVc[0](FR2,k,j,i) = ZERO_F;,
                d.RadVc[0](FR3,k,j,i) = ZERO_F;)
      }
    }
  }

  // Send it all, if needed
  d.SyncToDevice();
}
