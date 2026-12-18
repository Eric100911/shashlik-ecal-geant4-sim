/***************************************************************************************************
* Name of File
  * include/DetectorConfig.hh

* File Description
  * Defines namespaces DetectorConfig and BeamConfig
    * DetectorConfig : runtime settings for the detector geometry and materials.
    * BeamConfig : configuration constants for the particle beam used in the simulation.

* Remarks
  * C8H8 density is supplied by the detector macro.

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
  * Provides runtime settings for the detector geometry and materials.

* Remarks
  * C8H8 density is supplied by the detector macro.

***************************************************************************************************/

namespace DetectorConfig {

// Loaded from config/detector before initialization. Zero denotes a missing value.
inline G4String version;
inline G4String worldMaterial;
inline G4String activeMaterial = "C8H8_Demo";
inline G4int nx = 0, ny = 0, layerCount = 0;
inline G4double cellSizeX = 0., cellSizeY = 0.;
inline G4double spdThickness = 0., vacuumGapThickness = 0.;
inline G4double converterThickness = 0., psThickness = 0.;
inline G4double absorberThickness = 0., ecalActiveThickness = 0.;
inline G4double c8h8Density = 0.;
inline G4double worldSizeX = 0., worldSizeY = 0., worldSizeZ = 0.;

void Validate();

inline G4int CellCount() { return nx * ny; }
inline G4int VoxelCount() { return layerCount * CellCount(); }
inline G4double DetectorSizeX() { return nx * cellSizeX; }
inline G4double DetectorSizeY() { return ny * cellSizeY; }
inline G4double ConverterFrontZ() { return spdThickness + vacuumGapThickness; }
inline G4double PsFrontZ() { return ConverterFrontZ() + converterThickness + vacuumGapThickness; }
inline G4double EcalFrontZ() { return PsFrontZ() + psThickness; }
inline G4double PeriodThickness() { return absorberThickness + ecalActiveThickness; }
inline G4double DetectorBackZ() { return EcalFrontZ() + layerCount * PeriodThickness(); }

// Readout order is [layer][iy][ix]. Cell zero is at the upper left.
inline G4int CellId(G4int ix, G4int iy) { return iy * nx + ix; }
inline G4int CellX(G4int cell) { return cell % nx; }
inline G4int CellY(G4int cell) { return cell / nx; }
inline G4int VoxelId(G4int layer, G4int cell) { return layer * CellCount() + cell; }
inline G4int VoxelId(G4int layer, G4int iy, G4int ix) {
  return VoxelId(layer, CellId(ix, iy));
}
inline G4int VoxelLayer(G4int voxel) { return voxel / CellCount(); }
inline G4int VoxelCell(G4int voxel) { return voxel % CellCount(); }

struct VoxelIndices {
  G4int layer;
  G4int iy;
  G4int ix;
};

inline VoxelIndices DecodeVoxel(G4int voxel) {
  const auto cell = VoxelCell(voxel);
  return {VoxelLayer(voxel), CellY(cell), CellX(cell)};
}

inline G4double CellCenterX(G4int ix) { return (ix - (nx - 1) / 2.) * cellSizeX; }
inline G4double CellCenterY(G4int iy) { return ((ny - 1) / 2. - iy) * cellSizeY; }
inline G4double PeriodCenterZ(G4int layer) {
  return EcalFrontZ() + (layer + 0.5) * PeriodThickness();
}
inline G4double EcalActiveCenterZ(G4int layer) {
  return PeriodCenterZ(layer) + absorberThickness / 2.;
}

}  // namespace DetectorConfig

// The particle gun and cone angle can be overridden in a macro.
namespace BeamConfig {

constexpr char particle[] = "e-";
constexpr G4double kineticEnergy = 1. * CLHEP::GeV;
inline const G4ThreeVector position(0., 0., -5. * CLHEP::m);
inline const G4ThreeVector direction(0., 0., 1.);
constexpr G4int particlesPerEvent = 1;

}  // namespace BeamConfig

#endif
