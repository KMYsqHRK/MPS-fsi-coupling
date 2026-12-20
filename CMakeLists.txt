# MPS-fsi-coupling: partitioned fluid-structure coupling of MPS-Basic (fluid) and MPS_elastic (solid).
#
#   git clone --recursive https://github.com/KMYsqHRK/MPS-fsi-coupling.git
#   cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
#   cmake --build build
#
# Both engines are git submodules:
#   MPS-Basic   : fork KMYsqHRK/MPS-Basic, branch fsi-coupling (wall reaction force hook + bug fixes),
#                 compiled here directly from its sources (its CMakeLists always builds an executable "mps").
#   MPS_elastic : KMYsqHRK/MPS_elastic, added as a subproject (library target mps_elastic).
# All dependencies are fetched once here and shared by both engines.
cmake_minimum_required(VERSION 3.14)
project(mps_fsi_coupling VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED True)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
# yaml-cpp 0.9 / argparse declare old cmake_minimum_required versions
set(CMAKE_POLICY_VERSION_MINIMUM 3.5 CACHE STRING "" FORCE)

option(COUPLED_USE_OPENMP "Build with OpenMP (>= 4.5, range-based for loops are required)" ON)

# ------------------------------------------------------------------
# Dependencies (one version for both engines)
#   Eigen    : 5.0.0 (MPS-Basic: 5.0.0, MPS_elastic: 3.4.0)
#   yaml-cpp : 0.9.0 (MPS-Basic: 0.9.0, MPS_elastic: 0.8.0)
# ------------------------------------------------------------------
include(FetchContent)
set(BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_TESTING OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_DOC OFF CACHE BOOL "" FORCE)
set(EIGEN_BUILD_PKGCONFIG OFF CACHE BOOL "" FORCE)
set(EIGEN_MPL2_ONLY ON CACHE BOOL "" FORCE)
set(YAML_CPP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(YAML_CPP_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
set(YAML_CPP_BUILD_CONTRIB OFF CACHE BOOL "" FORCE)

FetchContent_Declare(eigen
  GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
  GIT_TAG 5.0.0
  GIT_SHALLOW TRUE)
FetchContent_Declare(yaml-cpp
  GIT_REPOSITORY https://github.com/jbeder/yaml-cpp.git
  GIT_TAG yaml-cpp-0.9.0
  GIT_SHALLOW TRUE)
FetchContent_Declare(argparse
  GIT_REPOSITORY https://github.com/p-ranav/argparse.git
  GIT_TAG v3.0
  GIT_SHALLOW TRUE)
FetchContent_Declare(fast-cpp-csv-parser
  GIT_REPOSITORY https://github.com/ben-strasser/fast-cpp-csv-parser.git
  GIT_TAG a71a87e700b0fb92645c6b124742cbf326e0f7b1)
FetchContent_MakeAvailable(eigen yaml-cpp argparse fast-cpp-csv-parser)

if(COUPLED_USE_OPENMP)
  find_package(OpenMP 4.5)
  if(NOT OpenMP_CXX_FOUND)
    message(WARNING "OpenMP not found. It runs on single thread.")
  endif()
endif()

function(coupled_link_common target)
  target_link_libraries(${target} PUBLIC Eigen3::Eigen PRIVATE yaml-cpp::yaml-cpp)
  if(COUPLED_USE_OPENMP AND OpenMP_CXX_FOUND)
    target_link_libraries(${target} PUBLIC OpenMP::OpenMP_CXX)
  endif()
endfunction()

# ------------------------------------------------------------------
# Fluid engine (MPS-Basic, global namespace)
# ------------------------------------------------------------------
file(GLOB_RECURSE MPS_FLUID_SOURCES CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/MPS-Basic/src/*.cpp)
list(FILTER MPS_FLUID_SOURCES EXCLUDE REGEX ".*/src/main\\.cpp$")
add_library(mps_fluid STATIC ${MPS_FLUID_SOURCES})
target_include_directories(mps_fluid PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/MPS-Basic/src ${fast-cpp-csv-parser_SOURCE_DIR})
coupled_link_common(mps_fluid)

# ------------------------------------------------------------------
# Elastic engine (MPS_elastic, namespace mps::elastic)
#   MPS_elastic's own CMakeLists provides the library target `mps_elastic` and reuses the
#   Eigen / yaml-cpp declared above (its standalone executable is not built as a subproject).
# ------------------------------------------------------------------
# The standalone solid executable (build/MPS_elastic/mps) is also built for the solid-only
# validation (coupled/validation/elastic_cantilever); no other target is named "mps" here.
set(MPS_ELASTIC_BUILD_EXECUTABLE ON)
add_subdirectory(MPS_elastic)

# ------------------------------------------------------------------
# Coupling layer + fsi executable
# ------------------------------------------------------------------
add_subdirectory(coupled)
