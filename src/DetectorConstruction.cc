#include "DetectorConstruction.hh"

#include <iomanip>
#include <sstream>

#include "DetectorConfig.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

namespace {

// Box dimensions here are full lengths. Only G4Box takes half lengths.
G4LogicalVolume* MakeBox(const G4String& name, G4Material* material,
                         G4double x, G4double y, G4double z)
{
  auto* box = new G4Box(name, x / 2., y / 2., z / 2.);
  return new G4LogicalVolume(box, material, name);
}

void PlaceAtZ(G4LogicalVolume* volume, G4LogicalVolume* mother, G4double z, G4int copy = 0)
{
  new G4PVPlacement(nullptr, {0., 0., z}, volume, volume->GetName(), mother, false, copy, true);
}

G4LogicalVolume* PlaceCells(const G4String& name, G4Material* material,
                            G4LogicalVolume* mother, G4double z, G4double thickness,
                            const G4Colour& colour)
{
  auto* cell = MakeBox(name, material, DetectorConfig::cellSizeX, DetectorConfig::cellSizeY,
                       thickness);
  cell->SetVisAttributes(G4VisAttributes(colour));
  for (G4int iy = 0; iy < DetectorConfig::ny; ++iy) {
    for (G4int ix = 0; ix < DetectorConfig::nx; ++ix) {
      const G4ThreeVector center(DetectorConfig::CellCenterX(ix), DetectorConfig::CellCenterY(iy), z);
      new G4PVPlacement(nullptr, center, cell, name, mother, false,
                        DetectorConfig::CellId(ix, iy), true);
    }
  }
  return cell;
}

}  // namespace

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  DetectorConfig::Validate();
  auto* nist = G4NistManager::Instance();
  auto* lead = nist->FindOrBuildMaterial("G4_Pb");
  auto* vacuum = nist->FindOrBuildMaterial("G4_Galactic");

  auto* c8h8 = DetectorConfig::activeMaterial == "C8H8_Demo"
      ? G4Material::GetMaterial("C8H8_Demo", false)
      : nist->FindOrBuildMaterial(DetectorConfig::activeMaterial);
  if (!c8h8 && DetectorConfig::activeMaterial == "C8H8_Demo") {
    c8h8 = new G4Material("C8H8_Demo", DetectorConfig::c8h8Density, 2);
    c8h8->AddElement(nist->FindOrBuildElement("C"), 8);
    c8h8->AddElement(nist->FindOrBuildElement("H"), 8);
  }
  if (!c8h8) {
    throw std::invalid_argument("Unknown active material: " + DetectorConfig::activeMaterial);
  }

  auto* medium = nist->FindOrBuildMaterial(DetectorConfig::worldMaterial);
  auto* world = MakeBox("World", medium, DetectorConfig::worldSizeX,
                        DetectorConfig::worldSizeY, DetectorConfig::worldSizeZ);
  world->SetVisAttributes(G4VisAttributes::GetInvisible());
  auto* worldPlacement = new G4PVPlacement(nullptr, {}, world, "World", nullptr, false, 0, true);

  const auto width = DetectorConfig::DetectorSizeX();
  const auto height = DetectorConfig::DetectorSizeY();
  spd_ = PlaceCells("SPD", c8h8, world, DetectorConfig::spdThickness / 2.,
                    DetectorConfig::spdThickness, {0.22, 0.48, 0.91});
  auto* gap = MakeBox("VacuumGap", vacuum, width, height, DetectorConfig::vacuumGapThickness);
  gap->SetVisAttributes(G4VisAttributes::GetInvisible());
  PlaceAtZ(gap, world, DetectorConfig::ConverterFrontZ() - DetectorConfig::vacuumGapThickness / 2.);
  converter_ = MakeBox("LeadConverter", lead, width, height, DetectorConfig::converterThickness);
  converter_->SetVisAttributes(G4VisAttributes(G4Colour(0.42, 0.44, 0.50)));
  PlaceAtZ(converter_, world, DetectorConfig::ConverterFrontZ() + DetectorConfig::converterThickness / 2.);
  PlaceAtZ(gap, world, DetectorConfig::PsFrontZ() - DetectorConfig::vacuumGapThickness / 2., 1);
  ps_ = PlaceCells("PS", c8h8, world, DetectorConfig::PsFrontZ() + DetectorConfig::psThickness / 2.,
                   DetectorConfig::psThickness, {0.97, 0.66, 0.21});

  // Fill one period in local coordinates, then place its complete daughter tree repeatedly.
  auto* period = MakeBox("EcalPeriod", vacuum, width, height, DetectorConfig::PeriodThickness());
  period->SetVisAttributes(G4VisAttributes::GetInvisible());
  absorber_ = MakeBox("EcalAbsorber", lead, width, height, DetectorConfig::absorberThickness);
  absorber_->SetVisAttributes(G4VisAttributes(G4Colour(0.67, 0.69, 0.73)));
  PlaceAtZ(absorber_, period, -DetectorConfig::ecalActiveThickness / 2.);
  ecalActive_ = PlaceCells("EcalActive", c8h8, period, DetectorConfig::absorberThickness / 2.,
                           DetectorConfig::ecalActiveThickness, {0.23, 0.66, 0.39});
  for (G4int layer = 0; layer < DetectorConfig::layerCount; ++layer) {
    PlaceAtZ(period, world, DetectorConfig::PeriodCenterZ(layer), layer);
  }

  // Normal incidence. The upstream converter is separate from the 66 ECAL periods.
  const auto converterX0 = DetectorConfig::converterThickness / lead->GetRadlen();
  const auto absorberX0 = DetectorConfig::layerCount * DetectorConfig::absorberThickness
                          / lead->GetRadlen();
  const auto activeX0 = DetectorConfig::layerCount * DetectorConfig::ecalActiveThickness
                        / c8h8->GetRadlen();
  std::ostringstream budget;
  budget << std::setprecision(12) << "MaterialBudget world=" << world->GetMaterial()->GetName()
         << " active=" << c8h8->GetName()
         << " density_g_cm3=" << c8h8->GetDensity() / (CLHEP::g / CLHEP::cm3)
         << " Pb_X0_mm=" << lead->GetRadlen() / CLHEP::mm
         << " C8H8_X0_mm=" << c8h8->GetRadlen() / CLHEP::mm
         << " converter_X0=" << converterX0 << " absorber_X0=" << absorberX0
         << " active_X0=" << activeX0 << " ecal_X0=" << absorberX0 + activeX0;
  G4cout << budget.str() << G4endl;
  G4cout << "Detector: " << width / CLHEP::mm << " x " << height / CLHEP::mm << " x "
         << DetectorConfig::DetectorBackZ() / CLHEP::mm << " mm, " << DetectorConfig::nx << " x "
         << DetectorConfig::ny << " cells per plane, " << DetectorConfig::layerCount
         << " ECAL periods, gaps: " << vacuum->GetName() << G4endl;
  return worldPlacement;
}
