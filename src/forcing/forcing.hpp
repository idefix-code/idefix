// ***********************************************************************************
// Idefix MHD astrophysical code
// Copyright(C) Geoffroy R. J. Lesur <geoffroy.lesur@univ-grenoble-alpes.fr>
// and other code contributors
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#ifndef FORCING_FORCING_HPP_
#define FORCING_FORCING_HPP_

#include <array>
#include <string>
#include <vector>

#include "idefix.hpp"
#include "input.hpp"
#include "OrnsteinUhlenbeckProcess.hpp"

enum ForcingType {iso3D, iso2D};

class DataBlock;

class Forcing {
 public:
  Forcing(Input&, DataBlock*);

  bool stillHaveForcing;
  real stopTime;

  void InitForcingParameters();          ///< init forcing parameters

  void InitForcingModes();               ///< init forcing modes given its type

  void ComputeForcing(real);             ///< compute the required forcing field at current time t

  void ComputePristineForcing(real);     ///< compute the pristine forcing field at current time t

  void ComputeSolenoidalForcing(real);   ///< compute the solenoidal part of the forcing field

  void ResetForcingTerms();              ///< fill the forcing field with zeros.

  void ShowConfig();                     ///< Show the forcing configuration

  // Separable phase factors exp(i k_dir * x_dir), stored per (cell, mode).
  // The full phase is exp(i k.x) = phaseIDir * phaseJDir * phaseKDir, so the
  // forcing field can be synthesised on the fly without any (mode, k, j, i)
  // array. Layout is (cell, mode) so that the inner loop over modes is
  // contiguous in memory.
  IdefixArray2D<Kokkos::complex<real>> phaseIDir;  ///< (np_tot[IDIR], nForcingModes)
  IdefixArray2D<Kokkos::complex<real>> phaseJDir;  ///< (np_tot[JDIR], nForcingModes)
  IdefixArray2D<Kokkos::complex<real>> phaseKDir;  ///< (np_tot[KDIR], nForcingModes)
  std::vector<std::array<std::string, 3>> modeNames;
  // Forcing terms
  IdefixArray4D<real> forcingTerm;
  IdefixArray4D<real> pristineForcingTerm;
  IdefixArray4D<real> solenoidalForcingTerm;
  OrnsteinUhlenbeckProcesses oUprocesses;

  int write;

 private:
  void ComputeAverageSoundSpeed();       ///< average sound speed of the current state

  DataBlock *data;
  int seed;
  std::string folder;

  int nForcingModes;
  real machNumber;
  real cs;
  real tcorr;
  real epsilon;
  IdefixArray2D<real> tcorrs;
  IdefixArray2D<real> means;
  IdefixArray2D<real> epsilons;
  IdefixHostArray2D<real> hostTcorrs;
  IdefixHostArray2D<real> hostMeans;
  IdefixHostArray2D<real> hostEpsilons;

  ForcingType forcingType;
  int normal2Diso;
  std::string normal2DisoStr;
  int haveSolenoidalForcing;

  IdefixArray2D<real> k3Diso;
  IdefixHostArray2D<real> k3DisoHost;
  IdefixArray2D<real> k2Diso;
  IdefixHostArray2D<real> k2DisoHost;
  IdefixArray2D<real> k3Dani;
  IdefixHostArray2D<real> k3DaniHost;
  IdefixArray2D<int> ellmVsh;
  IdefixHostArray2D<int> ellmVshHost;
  real kmin;
  real kmax;
  real kx0;
  real ky0;
  real kz0;
  real xbeg;
  real ybeg;
  real zbeg;
  real xend;
  real yend;
  real zend;
  int ellmin;
  int ellmax;
  int mmin;
  int mmax;
};

#endif // FORCING_FORCING_HPP_
