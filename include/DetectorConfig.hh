/***************************************************************************************************
* Name of File
  * include/DetectorConfig.hh

* File Description
  * Defines namespaces DetectorConfig and BeamConfig
    * DetectorConfig : configuration constants for the detector geometry and materials.
    * BeamConfig : configuration constants for the particle beam used in the simulation.

* Remarks
  * C8H8 assumed to have density of 1.0 g/cm3 for demonstration purposes.
  * TODO: Extend the interface to allow more flexible configuration.

* Update Log
  * 20261212 - Demo prompt from Chi Wang and ChatGPT. Implementation by Codex. Reviewed by Chi Wang.

***************************************************************************************************/

#ifndef CALO_DETECTOR_CONFIG_HH
#define CALO_DETECTOR_CONFIG_HH

#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

/***************************************************************************************************
* Name of Namespace
  * DetectorConfig

* Namespace Description
  * Provides configuration constants for the detector geometry and materials.

* Remarks
  * C8H8 assumed to have density of 1.0 g/cm3 for demonstration purposes.
  * TODO: Extend the detector geometry to include more layers, as per the real detector design.

***************************************************************************************************/

namespace DetectorConfig {

// Number of cells in x and y directions
constexpr G4int nx = 6;
constexpr G4int ny = 6;

// Size of each cell in x and y directions
constexpr G4double cellSizeX = 200. * mm;
constexpr G4double cellSizeY = 200. * mm;

// Z-direction thicknesses of various detector components
constexpr G4double spdThickness = 15. * mm;
constexpr G4double airGap1Thickness = 13. * mm;
constexpr G4double converterThickness = 15. * mm;
constexpr G4double airGap2Thickness = 13. * mm;
constexpr G4double psThickness = 15. * mm;
constexpr G4double absorberThickness = 2. * mm;
constexpr G4double ecalActiveThickness = 4. * mm;

// assuming C8H8 has a density of 1.0 g/cm3 for demonstration purposes
constexpr G4double c8h8Density = 1.0 * g / cm3;

// World volume dimensions
constexpr G4double worldSizeX = 2. * m;
constexpr G4double worldSizeY = 2. * m;
constexpr G4double worldSizeZ = 12. * m;

/***************************************************************************************************
* TODO: Extend the detector geometry to include more layers.
    * Real detector contains more interleaved layers of absorber and active material.
    * Expecting "constexpr G4int layerCount" in future updates.
    * Expecting "constexpr G4int CellId(G4int ix, G4int iy, G4int layer)" in future updates.
    * Expecting "constexpr G4double CellCenterZ(G4int layer)" in future updates.
***************************************************************************************************/

// Total number of cells and overall detector dimensions
constexpr G4int cellCount = nx * ny;
constexpr G4double detectorSizeX = nx * cellSizeX;
constexpr G4double detectorSizeY = ny * cellSizeY;

// Calculating the ID of each active detector cell from x and y indices.
constexpr G4int CellId(G4int ix, G4int iy) { return iy * nx + ix; }
constexpr G4double CellCenterX(G4int ix) { return (ix - (nx - 1) / 2.) * cellSizeX; }
constexpr G4double CellCenterY(G4int iy) { return (iy - (ny - 1) / 2.) * cellSizeY; }

}  // namespace DetectorConfig

/***************************************************************************************************
* Name of Namespace
  * BeamConfig

* Namespace Description
  * Configuration constants for the particle beam used in the simulation.

* Remarks
  * TODO: Extend the beam configuration to include more particle types and energies.
    * Our project shall contain e-, pi+, gamma and pi0, at various energies.

  * TODO: Consider whether to provide CLI or external config for beam parameters
    * Hard-coding beam parameters is not flexible for different simulation scenarios.

  * TODO: Beam incident angle smearing not implemented yet.
    * May consider, with proper configuration file, configured externally.

***************************************************************************************************/

namespace BeamConfig {

constexpr char particle[] = "e-";
constexpr G4double kineticEnergy = 1. * GeV;
const G4ThreeVector position(100. * mm, 100. * mm, -5. * m);
const G4ThreeVector direction(0., 0., 1.);
constexpr G4int particlesPerEvent = 1;

}  // namespace BeamConfig

#endif
