# Beamline Study Simulation
# Build: mkdir build && cd build && cmake .. && make
# Requires Geant4 (tested with 11.x) with visualization and UI

cmake_minimum_required(VERSION 3.16...3.27)
project(BeamlineSim)

find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

include_directories(${PROJECT_SOURCE_DIR}/include)

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

add_executable(beamline_sim beamline_sim.cc ${sources} ${headers})
target_link_libraries(beamline_sim ${Geant4_LIBRARIES})

# Copy macros to build directory
file(GLOB macros ${PROJECT_SOURCE_DIR}/*.mac)
foreach(macro ${macros})
    get_filename_component(macro_name ${macro} NAME)
    configure_file(${macro} ${PROJECT_BINARY_DIR}/${macro_name} COPYONLY)
endforeach()
