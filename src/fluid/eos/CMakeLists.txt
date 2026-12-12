######################################################################################
# Idefix MHD astrophysical code
#
# Source file src/fluid/eos/CMakeLists.txt
#
# Last modified : 11/2026
#
# Copyright(C) by :
# - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2023)
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

target_sources(idefix-core
  PRIVATE ${CMAKE_CURRENT_LIST_DIR}/eos.hpp
  PRIVATE ${CMAKE_CURRENT_LIST_DIR}/eos_template.hpp
  )
