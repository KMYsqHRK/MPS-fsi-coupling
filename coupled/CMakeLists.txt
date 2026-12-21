# Coupling layer. Built from the top-level CMakeLists.txt (../CMakeLists.txt).
add_executable(fsi
  src/main.cpp
  src/fsi_settings.cpp
  src/fsi_loader.cpp
  src/fluid_solid_coupler.cpp
  src/fsi_simulation.cpp
  src/moving_walls.cpp
)
# Engine headers are included as "MPS-Basic/src/xxx.hpp" / "MPS_elastic/src/xxx.hpp"
# (both engines use the same header file names).
target_include_directories(fsi PRIVATE ${PROJECT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/src)
target_link_libraries(fsi PRIVATE mps_fluid mps_elastic yaml-cpp::yaml-cpp argparse)
