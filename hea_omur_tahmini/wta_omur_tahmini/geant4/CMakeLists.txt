cmake_minimum_required(VERSION 3.16)
project(HEA_NotronSim)

find_package(Geant4 REQUIRED qt vis_all)
include(${Geant4_USE_FILE})

include_directories(${PROJECT_SOURCE_DIR}/include)

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

add_executable(omur_notron main.cc ${sources} ${headers})
target_link_libraries(omur_notron ${Geant4_LIBRARIES})

file(MAKE_DIRECTORY ${PROJECT_BINARY_DIR}/results)
