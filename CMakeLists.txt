######################################################################################
# Idefix MHD astrophysical code
#
# Source file CMakeLists.txt
#
# Last modified : 08/2026
#
# Copyright(C) by :
# - Geoffroy Lesur <geoffroy.lesur@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021 - 2026)
# - Soufiane Baghdadi <soufiane.baghdadi@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2021)
# - Alankar Dutta <dutta.alankar@gmail.com> (MPA Garching - 2023 - 2026)
# - Nicolas Aunai <nicolas.aunai@lpp.polytechnique.fr> (LPP - 2024)
# - Sébastien Valat <sebastien.valat@univ-grenoble-alpes.fr> (IPAG/UGA/CNRS - 2026)
# and other code contributors
#
# Licensed under CeCILL 2.1 License, see COPYING for more information
######################################################################################

cmake_minimum_required(VERSION 3.16)
if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "" FORCE)
endif()
set (CMAKE_CXX_STANDARD 20)

set(Idefix_VERSION_MAJOR 2)
set(Idefix_VERSION_MINOR 4)
set(Idefix_VERSION_PATCH 0)

project (idefix VERSION 2.4.0)
option(Idefix_MHD "enable MHD" OFF)
option(Idefix_MPI "enable Message Passing Interface parallelisation" OFF)
option(Idefix_HIGH_ORDER_FARGO "Force Fargo to use a PPM reconstruction scheme" OFF)
option(Idefix_DEBUG "Enable Idefix debug features (makes the code very slow)" OFF)
option(Idefix_GTEST "Enable building unittests with GoogleTest framework" OFF)
option(Idefix_RUNTIME_CHECKS "Enable runtime sanity checks" OFF)
option(Idefix_WERROR "Treat compiler warnings as errors" OFF)
option(Idefix_PYTHON "Enable python bindings (requires pybind11)" OFF)
option(Idefix_FFT "Enable FFT (requires dedicated FFT library)" OFF)
option(Idefix_MPI_GPU_DIRECT "Enable usage of GPU direct to avoid CPU-GPU copies for MPI messages." ON)
option(Idefix_MPI_GPU_FORCE_COPY "When GPU_DIRECT is disabled, force using transfers for validation purpose." OFF)
mark_as_advanced(Idefix_MPI_GPU_FORCE_TRANSFERS)
option(Idefix_SUPPRESS_FMA "Disable FMA (fused multiply-add) contraction/codegen. Useful for code validation across architectures." OFF)
set(Idefix_PROBLEM_DIR "${CMAKE_BINARY_DIR}" CACHE STRING "Problem directory to build for.")
set(Idefix_CXX_FLAGS "" CACHE STRING "Additional compiler/linker flag")
set(Idefix_DEFS "definitions.hpp" CACHE FILEPATH "Problem definition header file")
option(Idefix_CUSTOM_EOS "Use custom equation of state" OFF)
if(Idefix_CUSTOM_EOS)
  set(Idefix_CUSTOM_EOS_FILE "eos_custom.hpp" CACHE FILEPATH "Custom equation of state source file")
endif()
set(Idefix_RECONSTRUCTION "Linear" CACHE STRING "Type of cell reconstruction scheme")
option(Idefix_HDF5 "Enable HDF5 I/O (requires HDF5 library)" OFF)
if(Idefix_MHD)
  option(Idefix_EVOLVE_VECTOR_POTENTIAL "Evolve the vector potential instead of the field (helps reducing div(B) in long runs)" OFF)
endif()
set_property(CACHE Idefix_RECONSTRUCTION PROPERTY STRINGS Constant Linear LimO3 Parabolic)
set(Idefix_PRECISION "Double" CACHE STRING "Precision of arithmetics")
set_property(CACHE Idefix_PRECISION PROPERTY STRINGS Double Single)

set(Idefix_LOOP_PATTERN "Default" CACHE STRING "Loop pattern for idefix_for")
set_property(CACHE Idefix_LOOP_PATTERN PROPERTY STRINGS Default SIMD Range MDRange TeamPolicy TeamPolicyInnerVector)

set(Idefix_MPI_MODE "Persistent" CACHE STRING "MPI communication mode to use.")
set_property(CACHE Idefix_MPI_MODE PROPERTY STRINGS Persistent Blocking NonBlocking)
mark_as_advanced(Idefix_MPI_MODE)

# load git revision tools
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake/")
include(GetGitRevisionDescription)
include(ReplaceIdefixSource)
include(AddIdefixSource)
include(SetIdefixProperty)
include(SetRequiredBuildSettingsForGCC8)
include(CheckHdf5ParallelSupport)
include(SuppressFMA)
include(HandleDeps)

# enable tests
if (Idefix_GTEST)
  # enable supports of "make test"
  enable_testing()

  # it not, download it internally to the project
  GoogleTestDownloadAndLink()
endif()

#Idefix requires Cuda Lambdas (experimental)
if(Kokkos_ENABLE_CUDA)
  set(Kokkos_ENABLE_CUDA_LAMBDA ON CACHE BOOL "Idefix requires lambdas on Cuda" FORCE)
  # CUDA_MALLOC_ASYNC disbaled by default in Kokkos 4.5, so not required here
  #set(Kokkos_ENABLE_IMPL_CUDA_MALLOC_ASYNC OFF CACHE BOOL "Disable Async malloc to avoid bugs on PSM2" FORCE)
endif()

# Add kokkos CMAKE files (required early since these set compiler options)
add_subdirectory(src/kokkos ${CMAKE_BINARY_DIR}/build/kokkos)
include_directories(${Kokkos_INCLUDE_DIRS_RET})



# Add Idefix CXX Flags
add_compile_options(${Idefix_CXX_FLAGS})



# Add filesystem libraries for GCC8
set_required_build_settings_for_GCC8()

if(Idefix_WERROR)
  if(Kokkos_ENABLE_CUDA)
    add_compile_options(-Xcudafe --promote_warnings)
  else()
    add_compile_options(-Werror)
  endif()
endif()

# add tests
# unittests: non-MPI tests. unittests_mpi: MPI-only tests (test*MPI.cpp files),
# only built when Idefix_MPI=ON, to be run with mpirun -np N ./unittests_mpi
if (Idefix_GTEST)
  add_executable(unittests)
  target_link_libraries(unittests GTest::gtest GTest::gmock)
  add_test(NAME unittests COMMAND unittests)
  if (Idefix_MPI)
    add_executable(unittests_mpi)
    target_link_libraries(unittests_mpi GTest::gtest GTest::gmock)
    add_test(NAME unittests_mpi COMMAND unittests_mpi)
  endif()
endif()

# sub directories should be called after add_executable
# because the binary target "idefix" should be defined
# before adding source files via "target_sources"
# create target binary "idefix"
add_executable(idefix)
add_library(idefix-core STATIC)
add_subdirectory(src build)

# link idefix-core where it should
target_link_libraries(idefix idefix-core)
if (Idefix_GTEST)
  target_link_libraries(unittests idefix-core)
  if (Idefix_MPI)
    target_link_libraries(unittests_mpi idefix-core)
  endif()
endif()

# make absolute
get_filename_component(Idefix_PROBLEM_DIR_ABS ${Idefix_PROBLEM_DIR} ABSOLUTE BASE_DIR ${PROJECT_BINARY_DIR})

if(EXISTS ${Idefix_PROBLEM_DIR_ABS}/setup.cpp)
  target_sources(idefix PRIVATE ${Idefix_PROBLEM_DIR_ABS}/setup.cpp)
else()
  message(WARNING "No specific setup.cpp found in the problem directory (this message can be ignored if using python to define your problem)")
endif()

# If a CMakeLists.txt is in the problem dir (for problem-specific source files)
# then read it
if(EXISTS ${Idefix_PROBLEM_DIR_ABS}/CMakeLists.txt)
  message(STATUS "Including problem-specific CMakeLists in '${Idefix_PROBLEM_DIR_ABS}'")
  add_subdirectory(${Idefix_PROBLEM_DIR_ABS} build/setup)
endif()

# Add FFT library if requested
if(Idefix_FFT)
  include(FetchContent)
  FetchContent_Declare(KokkosFFT
    GIT_REPOSITORY https://github.com/kokkos/kokkos-fft
    GIT_TAG "28cbdc0bb8e5205992c42d82b63716fe56a8f058" # Kokkos-fft v2.0.0
  )
  FetchContent_MakeAvailable(KokkosFFT)
  add_compile_definitions("WITH_FFT")
endif()

if(Idefix_MHD)
  add_compile_definitions("MHD=YES")
else()
  add_compile_definitions("MHD=NO")
endif()

if(Idefix_MPI)
  add_compile_definitions("WITH_MPI")
  find_package(MPI REQUIRED)
  target_link_libraries(idefix-core PUBLIC MPI::MPI_CXX)
  add_subdirectory(src/mpi)
endif()

if (Idefix_MPI_GPU_DIRECT)
  add_compile_definitions("WITH_MPI_GPU_DIRECT")
endif()

if(Idefix_HDF5)
  add_compile_definitions("WITH_HDF5")
  if(Idefix_MPI)
    set(HDF5_PREFER_PARALLEL TRUE)
  endif()
  target_sources(idefix-core
    PRIVATE src/output/xdmf.cpp
    PRIVATE src/output/xdmf.hpp
  )
  # Prefer imported targets (matches older working behavior), then fall back.
  find_package(HDF5 QUIET COMPONENTS C)
  if(NOT HDF5_FOUND)
    find_package(HDF5 REQUIRED MODULE COMPONENTS C)
  endif()

  set(_idefix_hdf5_link_items "${HDF5_LIBRARIES}")
  if(TARGET hdf5::hdf5)
    set(_idefix_hdf5_link_items hdf5::hdf5)
  elseif(TARGET HDF5::HDF5)
    set(_idefix_hdf5_link_items HDF5::HDF5)
  endif()

  target_link_libraries(idefix-core PUBLIC ${_idefix_hdf5_link_items})
  message(STATUS "Found HDF5 include directories: ${HDF5_INCLUDE_DIRS}")
  target_include_directories(idefix-core PUBLIC "${HDF5_INCLUDE_DIRS}")
  if(Idefix_MPI)
    CheckHdf5ParallelSupport("${_idefix_hdf5_link_items}")
    if(NOT IDEFIX_HDF5_IS_PARALLEL)
      message(FATAL_ERROR "Parallel HDF5 required for Idefix_MPI but the found HDF5 library does not support it")
    endif()
  endif()
  message(STATUS "XDMF (hdf5+xmf) dumps enabled")
else()
  set(Idefix_HDF5 OFF)
endif()

if(Idefix_PYTHON)
  add_compile_definitions("WITH_PYTHON")
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development)

  execute_process(
    COMMAND "${Python3_EXECUTABLE}" -m pybind11 --cmakedir
    OUTPUT_VARIABLE PYBIND11_CMAKE_DIR
    OUTPUT_STRIP_TRAILING_WHITESPACE
    COMMAND_ERROR_IS_FATAL ANY
  )

  list(APPEND CMAKE_PREFIX_PATH "${PYBIND11_CMAKE_DIR}")
  if (NOT DEFINED Python_FIND_FRAMEWORK)
    set(Python_FIND_FRAMEWORK "LAST") # Use Apple's python only at last resort on Macos
  endif ()
  set(PYBIND11_FINDPYTHON ON CACHE BOOL "Idefix requires python" FORCE)
  find_package(pybind11 REQUIRED)
  target_link_libraries(idefix-core PUBLIC pybind11::embed)
  target_sources(idefix-core
    PUBLIC src/pydefix.cpp
    PUBLIC src/pydefix.hpp
  )
endif()

if(Idefix_DEBUG)
  add_compile_definitions("DEBUG")
  set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O0 -g")
endif()

if(Idefix_RUNTIME_CHECKS)
  add_compile_definitions("RUNTIME_CHECKS")
endif()

if(Idefix_HIGH_ORDER_FARGO)
  add_compile_definitions("HIGH_ORDER_FARGO")
endif()

if(Idefix_EVOLVE_VECTOR_POTENTIAL)
  add_compile_definitions("EVOLVE_VECTOR_POTENTIAL")
endif()

# determine idefix version from git
git_describe(GIT_SHA1)
set(Idefix_VERSION ${Idefix_VERSION_MAJOR}.${Idefix_VERSION_MINOR}.${Idefix_VERSION_PATCH}-${GIT_SHA1})
configure_file(
    ${CMAKE_SOURCE_DIR}/src/version.h.in
    ${CMAKE_BINARY_DIR}/build/generated/version.h
    @ONLY
)

if(NOT ${Idefix_DEFS} STREQUAL "definitions.hpp")
  add_compile_definitions("DEFINITIONS_FILE=\"${Idefix_DEFS}\"")
endif()

if(Idefix_CUSTOM_EOS)
  add_compile_definitions("EOS_FILE=\"${Idefix_CUSTOM_EOS_FILE}\"")
endif()

# Order of the scheme
if(${Idefix_RECONSTRUCTION} STREQUAL "Constant")
  add_compile_definitions("ORDER=1")
elseif(${Idefix_RECONSTRUCTION} STREQUAL "Linear")
  add_compile_definitions("ORDER=2")
elseif(${Idefix_RECONSTRUCTION} STREQUAL "LimO3")
  add_compile_definitions("ORDER=3")
elseif(${Idefix_RECONSTRUCTION} STREQUAL "Parabolic")
  add_compile_definitions("ORDER=4")
else()
  message(ERROR "Reconstruction type '${Idefix_RECONSTRUCTION}' is invalid")
endif()

#Loop type
if(${Idefix_LOOP_PATTERN} STREQUAL "SIMD")
  if(Kokkos_ENABLE_OPENMP)
    message(ERROR "SIMD loop pattern is incompatible with OPENMP")
  endif()
  if(Kokkos_ENABLE_CUDA)
    message(ERROR "SIMD loop pattern is incompatible with Cuda")
  endif()
  if(Kokkos_ENABLE_HIP)
    message(ERROR "SIMD loop pattern is incompatible with HIP")
  endif()
  add_compile_definitions("LOOP_PATTERN_SIMD")
elseif(${Idefix_LOOP_PATTERN} STREQUAL "Range")
  add_compile_definitions("LOOP_PATTERN_1DRANGE")
elseif(${Idefix_LOOP_PATTERN} STREQUAL "MDRange")
  add_compile_definitions("LOOP_PATTERN_MDRANGE")
elseif(${Idefix_LOOP_PATTERN} STREQUAL "TeamPolicy")
  add_compile_definitions("LOOP_PATTERN_TPX")
elseif(${Idefix_LOOP_PATTERN} STREQUAL "TeamPolicyInnerVector")
  add_compile_definitions("LOOP_PATTERN_TPTTRTVR")
elseif(NOT ${Idefix_LOOP_PATTERN} STREQUAL "Default")
  message(ERROR "Unknown loop Pattern")
endif()

# precision
if(${Idefix_PRECISION} STREQUAL "Single")
  add_compile_definitions("SINGLE_PRECISION")
endif()

# MPI mode
if(${Idefix_MPI_MODE} STREQUAL "Persistent")
  add_compile_definitions("COMMUNICATION_MODE_PERSISTENT")
elseif(${Idefix_MPI_MODE} STREQUAL "NonBlocking")
  add_compile_definitions("COMMUNICATION_MODE_NON_BLOCKING")
else(NOT ${Idefix_MPI_MODE} STREQUAL "Blocking")
  message(ERROR "Unknown MPI communication mode : Idefix_MPI_MODE=${Idefix_MPI_MODE}")
endif()

# GPU direct disabled and force transfers
if (${Idefix_MPI_GPU_FORCE_COPY})
  add_compile_definitions("WITH_GPU_FORCE_COPY")
endif()

target_include_directories(idefix-core PUBLIC
                           "${Idefix_PROBLEM_DIR_ABS}"
                           )
target_include_directories(idefix-core PUBLIC
                           src/kokkos/core/src
                           src/dataBlock
                           src/dataBlock/planetarySystem
                           src/fluid
                           src/fluid/boundary
                           src/fluid/braginskii
                           src/fluid/constrainedTransport
                           src/fluid/eos
                           src/fluid/RiemannSolver
                           src/fluid/RiemannSolver/HDsolvers
                           src/fluid/RiemannSolver/MHDsolvers
                           src/fluid/RiemannSolver/Dustsolvers
                           src/fluid/RiemannSolver/Radiationsolvers
                           src/fluid/tracer
                           src/forcing
                           src/output
                           src/rkl
                           src/gravity
                           src/utils
                           src/utils/fft
                           src/utils/iterativesolver
                           src/mpi
                           src
                           )

target_link_libraries(idefix-core PUBLIC Kokkos::kokkos)

# Link KokkosFFT if enabled
if(Idefix_FFT)
  target_include_directories(idefix-core PUBLIC ${KokkosFFT_SOURCE_DIR}/fft/src ${KokkosFFT_SOURCE_DIR}/common/src)
  target_link_libraries(idefix-core PUBLIC KokkosFFT::fft)
endif()

# Generate header with compiler information (name, flags, path)
configure_file(
    ${CMAKE_SOURCE_DIR}/src/compiler_info.h.in
    ${CMAKE_BINARY_DIR}/build/generated/compiler_info.h
    @ONLY
)
# Make sure the generated header is on the include path
target_include_directories(idefix-core PRIVATE ${CMAKE_BINARY_DIR}/build/generated)
if (Idefix_GTEST)
  target_include_directories(unittests PRIVATE ${CMAKE_BINARY_DIR}/build/generated)
  if (Idefix_MPI)
    target_include_directories(unittests_mpi PRIVATE ${CMAKE_BINARY_DIR}/build/generated)
  endif()
endif()

# disable FMA if needed
if(Idefix_SUPPRESS_FMA)
  message(STATUS "FMA (fused multiply-add) contraction/codegen is disabled")
  target_suppress_fma(idefix)
  target_suppress_fma(idefix-core)
  if (Idefix_GTEST)
    target_suppress_fma(unittests)
    if (Idefix_MPI)
      target_suppress_fma(unittests_mpi)
    endif()
  endif()
endif()

# Add FFT source files if enabled
if(Idefix_FFT)
  add_subdirectory(src/utils/fft)
endif()

message(STATUS "Idefix final configuration")
if(Idefix_EVOLVE_VECTOR_POTENTIAL)
  message(STATUS "    MHD:  ${Idefix_MHD} (Vector potential)")
else()
  message(STATUS "    MHD:  ${Idefix_MHD}")
endif()
message(STATUS "    MPI:  ${Idefix_MPI}")
message(STATUS "    HDF5: ${Idefix_HDF5}")
message(STATUS "    FFT:  ${Idefix_FFT}")
message(STATUS "    Python: ${Idefix_PYTHON}")
message(STATUS "    GPU direct: ${Idefix_MPI_GPU_DIRECT}")
message(STATUS "    Reconstruction: ${Idefix_RECONSTRUCTION}")
message(STATUS "    Precision: ${Idefix_PRECISION}")
message(STATUS "    Version: ${Idefix_VERSION}")
message(STATUS "    Problem directory: '${Idefix_PROBLEM_DIR}'")
message(STATUS "    Problem definitions: '${Idefix_DEFS}'")
if(Idefix_CUSTOM_EOS)
  message(STATUS "    EOS: Custom file '${Idefix_CUSTOM_EOS_FILE}'")
endif()
