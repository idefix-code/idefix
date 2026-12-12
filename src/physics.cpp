// ***********************************************************************************
// Idefix MHD astrophysical code
//
// Source file src/physics.cpp
//
// Last modified : 11/2026
//
// Copyright(C) by :
// - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
//
// Licensed under CeCILL 2.1 License, see COPYING for more information
// ***********************************************************************************

#include <string>
#include "physics.hpp"
#include "input.hpp"

Physics ParsePhysics(Input &input) {
  Physics physics;

  #ifdef EOS_FILE
    // A custom EOS file is a compile-time feature: it forces the EOS type
    physics.eos = EosType::Custom;
    physics.haveEnergy = true;
    physics.isothermal = false;
  #else
    std::string eosString = input.GetOrSet<std::string>("Hydro","eos",0,"adiabatic");
    if(eosString.compare("adiabatic") == 0) {
      physics.eos = EosType::Adiabatic;
      physics.haveEnergy = true;
      physics.isothermal = false;
    } else if(eosString.compare("isothermal") == 0) {
      physics.eos = EosType::Isothermal;
      physics.haveEnergy = false;
      physics.isothermal = true;
    } else {
      std::stringstream msg;
      msg << "Unknown eos \"" << eosString << "\" in [Hydro]."
          << " Use \"adiabatic\" or \"isothermal\"." << std::endl;
      IDEFIX_ERROR(msg);
    }
  #endif

  physics.mhd = input.GetOrSet<bool>("Hydro","mhd",0,false);
  physics.dust = false;
  physics.hasEos = true;

  // Fixed field layout: RHO, MX1..3, ENG, BX1..3 -> all 8 slots always allocated
  physics.nSlots = NVAR_MAX;
  // Active field count (prefix bound): density + 3 momenta + 3 B (if MHD) + energy (if HD).
  // For MHD all 8 slots are bounded in loops (the ENG slot is simply carried, unused,
  // when isothermal); for HD the BX slots are excluded.
  physics.nvar = physics.mhd ? NVAR_MAX : 1 + 3 + (physics.haveEnergy ? 1 : 0);

  return physics;
}
