#include "DetectorMessenger.hh"

#include <cmath>
#include <limits>
#include <stdexcept>

#include "DetectorConfig.hh"

namespace {
void Positive(G4GenericMessenger::Command& command)
{
  command.SetStates(G4State_PreInit);
  command.SetParameterName("value", false).SetRange("value > 0");
}
}  // namespace

DetectorMessenger::DetectorMessenger()
{
  calo_.DeclareProperty("version", DetectorConfig::version).SetStates(G4State_PreInit);
  world_.DeclareProperty("material", DetectorConfig::worldMaterial)
      .SetCandidates("G4_Galactic G4_AIR").SetStates(G4State_PreInit);
  Positive(world_.DeclarePropertyWithUnit("sizeX", "mm", DetectorConfig::worldSizeX));
  Positive(world_.DeclarePropertyWithUnit("sizeY", "mm", DetectorConfig::worldSizeY));
  Positive(world_.DeclarePropertyWithUnit("sizeZ", "mm", DetectorConfig::worldSizeZ));
  Positive(geometry_.DeclareProperty("nx", DetectorConfig::nx));
  Positive(geometry_.DeclareProperty("ny", DetectorConfig::ny));
  Positive(geometry_.DeclarePropertyWithUnit("cellSizeX", "mm", DetectorConfig::cellSizeX));
  Positive(geometry_.DeclarePropertyWithUnit("cellSizeY", "mm", DetectorConfig::cellSizeY));
  Positive(geometry_.DeclarePropertyWithUnit("spdThickness", "mm", DetectorConfig::spdThickness));
  Positive(geometry_.DeclarePropertyWithUnit("gapThickness", "mm", DetectorConfig::vacuumGapThickness));
  Positive(geometry_.DeclarePropertyWithUnit("converterThickness", "mm", DetectorConfig::converterThickness));
  Positive(geometry_.DeclarePropertyWithUnit("psThickness", "mm", DetectorConfig::psThickness));
  Positive(ecal_.DeclareProperty("layerCount", DetectorConfig::layerCount));
  Positive(ecal_.DeclarePropertyWithUnit("absorberThickness", "mm", DetectorConfig::absorberThickness));
  Positive(ecal_.DeclarePropertyWithUnit("activeThickness", "mm", DetectorConfig::ecalActiveThickness));
  material_.DeclareProperty("activeMaterial", DetectorConfig::activeMaterial)
      .SetCandidates("C8H8_Demo G4_POLYSTYRENE").SetStates(G4State_PreInit);
  Positive(material_.DeclarePropertyWithUnit("c8h8Density", "g/cm3", DetectorConfig::c8h8Density));
}

void DetectorConfig::Validate()
{
  if (version.empty() || worldMaterial.empty() || nx <= 0 || ny <= 0 || layerCount <= 0) {
    throw std::invalid_argument("Load a complete detector macro before /run/initialize");
  }
  for (auto value : {cellSizeX, cellSizeY, spdThickness, vacuumGapThickness, converterThickness,
                     psThickness, absorberThickness, ecalActiveThickness,
                     worldSizeX, worldSizeY, worldSizeZ}) {
    if (!std::isfinite(value) || value <= 0.) {
      throw std::invalid_argument("All dimensions must be finite and positive");
    }
  }
  if (activeMaterial == "C8H8_Demo" && (!std::isfinite(c8h8Density) || c8h8Density <= 0.)) {
    throw std::invalid_argument("C8H8_Demo requires a finite, positive density");
  }
  if (nx > std::numeric_limits<G4int>::max() / ny / layerCount) {
    throw std::invalid_argument("Voxel indices exceed G4int");
  }
  if (DetectorSizeX() > worldSizeX || DetectorSizeY() > worldSizeY ||
      DetectorBackZ() > worldSizeZ / 2.) {
    throw std::invalid_argument("Detector extends outside the world");
  }
}
