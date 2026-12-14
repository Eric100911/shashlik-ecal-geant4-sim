cmake_minimum_required(VERSION 3.16)
project(CalorimeterDemo LANGUAGES CXX)

find_package(Geant4 11 REQUIRED ui_all vis_all)

add_executable(calo_demo
  main.cc
  src/ActionInitialization.cc
  src/DetectorConstruction.cc
  src/DetectorMessenger.cc
  src/EventAction.cc
  src/PrimaryGeneratorAction.cc
  src/RunAction.cc
  src/SteppingAction.cc
)
target_include_directories(calo_demo PRIVATE include)
target_link_libraries(calo_demo PRIVATE ${Geant4_LIBRARIES})
# Resolve macro includes directly from source, even when launched from build/.
execute_process(COMMAND git describe --always --dirty --abbrev=12
  WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
  OUTPUT_VARIABLE CALO_REVISION OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT CALO_REVISION)
  set(CALO_REVISION unknown)
endif()
target_compile_definitions(calo_demo PRIVATE
  CALO_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}" CALO_REVISION="${CALO_REVISION}")
