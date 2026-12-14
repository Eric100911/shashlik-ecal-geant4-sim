/***************************************************************************************************
* Name of File
  * include/DetectorConfig.hh

* File Description
  * Defines namespaces DetectorConfig and BeamConfig
    * DetectorConfig : configuration constants for the detector geometry and materials.
    * BeamConfig : configuration constants for the particle beam used in the simulation.

* Remarks
  * C8H8 assumed to have density of 1.0 g/cm3 for demonstration purposes.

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

***************************************************************************************************/

namespace DetectorConfig {

constexpr G4int nx = 10;
constexpr G4int ny = 10;
constexpr G4int layerCount = 66;
constexpr G4int cellCount = nx * ny;
constexpr G4int voxelCount = layerCount * cellCount;
constexpr G4double cellSizeX = 40.4 * CLHEP::mm;
constexpr G4double cellSizeY = 40.4 * CLHEP::mm;
constexpr G4double detectorSizeX = nx * cellSizeX;
constexpr G4double detectorSizeY = ny * cellSizeY;

constexpr G4double spdThickness = 15. * CLHEP::mm;
constexpr G4double vacuumGapThickness = 13. * CLHEP::mm;
constexpr G4double converterThickness = 15. * CLHEP::mm;
constexpr G4double psThickness = 15. * CLHEP::mm;
constexpr G4double absorberThickness = 2. * CLHEP::mm;
constexpr G4double ecalActiveThickness = 4. * CLHEP::mm;
constexpr G4double converterFrontZ = spdThickness + vacuumGapThickness;
constexpr G4double psFrontZ = converterFrontZ + converterThickness + vacuumGapThickness;
constexpr G4double ecalFrontZ = psFrontZ + psThickness;
constexpr G4double periodThickness = absorberThickness + ecalActiveThickness;
constexpr G4double detectorBackZ = ecalFrontZ + layerCount * periodThickness;

// Provisional density until the scintillator material has been confirmed.
constexpr G4double c8h8Density = 1.0 * CLHEP::g / CLHEP::cm3;
constexpr G4double worldSizeX = 2. * CLHEP::m;
constexpr G4double worldSizeY = 2. * CLHEP::m;
constexpr G4double worldSizeZ = 12. * CLHEP::m;

// Readout order is [layer][iy][ix]. Cell zero is at the upper left.
constexpr G4int CellId(G4int ix, G4int iy) { return iy * nx + ix; }
constexpr G4int CellX(G4int cell) { return cell % nx; }
constexpr G4int CellY(G4int cell) { return cell / nx; }
constexpr G4int VoxelId(G4int layer, G4int cell) { return layer * cellCount + cell; }
constexpr G4int VoxelId(G4int layer, G4int iy, G4int ix) {
  return VoxelId(layer, CellId(ix, iy));
}
constexpr G4int VoxelLayer(G4int voxel) { return voxel / cellCount; }
constexpr G4int VoxelCell(G4int voxel) { return voxel % cellCount; }

struct VoxelIndices {
  G4int layer;
  G4int iy;
  G4int ix;
};

constexpr VoxelIndices DecodeVoxel(G4int voxel) {
  const auto cell = VoxelCell(voxel);
  return {VoxelLayer(voxel), CellY(cell), CellX(cell)};
}

constexpr G4double CellCenterX(G4int ix) { return (ix - (nx - 1) / 2.) * cellSizeX; }
constexpr G4double CellCenterY(G4int iy) { return ((ny - 1) / 2. - iy) * cellSizeY; }
constexpr G4double PeriodCenterZ(G4int layer) {
  return ecalFrontZ + (layer + 0.5) * periodThickness;
}
constexpr G4double EcalActiveCenterZ(G4int layer) {
  return PeriodCenterZ(layer) + absorberThickness / 2.;
}

}  // namespace DetectorConfig

// The particle gun and cone angle can be overridden in a macro.
namespace BeamConfig {

constexpr char particle[] = "e-";
constexpr G4double kineticEnergy = 1. * CLHEP::GeV;
inline const G4ThreeVector position(DetectorConfig::CellCenterX(DetectorConfig::nx / 2),
                                    DetectorConfig::CellCenterY(DetectorConfig::ny / 2),
                                    -5. * CLHEP::m);
inline const G4ThreeVector direction(0., 0., 1.);
constexpr G4int particlesPerEvent = 1;

}  // namespace BeamConfig

#endif
