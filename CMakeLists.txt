cmake_minimum_required(VERSION 3.16)
project(CalorimeterDemo LANGUAGES CXX)

find_package(Geant4 11 REQUIRED ui_all vis_all)

add_executable(calo_demo
  main.cc
  src/ActionInitialization.cc
  src/DetectorConstruction.cc
  src/EventAction.cc
  src/PrimaryGeneratorAction.cc
  src/RunAction.cc
  src/SteppingAction.cc
)
target_include_directories(calo_demo PRIVATE include)
target_link_libraries(calo_demo PRIVATE ${Geant4_LIBRARIES})
target_compile_definitions(calo_demo PRIVATE CALO_MACRO_DIR="${CMAKE_CURRENT_BINARY_DIR}/macros")

foreach(macro IN ITEMS check_geometry.mac check_event_reset.mac run_electron.mac
                       run_gamma.mac run_pion.mac run_boundary.mac vis.mac vis_scene.mac
                       vis_offscreen.mac)
  configure_file(macros/${macro} macros/${macro} COPYONLY)
endforeach()
