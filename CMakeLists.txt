cmake_minimum_required(VERSION 3.5)
project(DAMSA_beamtest_simulation CXX)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(beamlineSim ${sources})
target_include_directories(beamlineSim PRIVATE ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(beamlineSim ${Geant4_LIBRARIES})

# the macros are used from the build directory
file(GLOB macros ${PROJECT_SOURCE_DIR}/macros/*.mac)
foreach(macro ${macros})
  configure_file(${macro} ${PROJECT_BINARY_DIR} COPYONLY)
endforeach()
