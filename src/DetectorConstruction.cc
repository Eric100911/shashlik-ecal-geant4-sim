#include "DetectorConstruction.hh"

#include "DetectorConfig.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

/*******************************************************************************
* Name of Function
  * DetectorConstruction::Construct

* Funtion Description
  * Constructs the detector geometry and returns the world volume.
    * Defines the materials and dimensions of the detector components;
    * Places detector components in the world volume;
    * Sets visualization attributes for the components.

* Args
  * None

* Returns
  * G4VPhysicalVolume* - pointer to the world volume

* Remarks
  * Namespace DetectorConfig provides predefined configuration constants.

* Update Log
  * 20261212 - Demo by Codex. Reviewed by Chi Wang (chi-wang22).
*******************************************************************************/

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  using namespace DetectorConfig;

  // Importing NIST manager to access predefined materials, air and lead in this case.
  auto* nist = G4NistManager::Instance();
  auto* air = nist->FindOrBuildMaterial("G4_AIR");
  auto* lead = nist->FindOrBuildMaterial("G4_Pb");

  // C8H8 Demo is a custom material defined according to the task requirements.
  // TODO: Check actual density of C8H8_Demo, currently using a provisional value.
  auto* c8h8 = G4Material::GetMaterial("C8H8_Demo", false);
  if (!c8h8) {
    c8h8 = new G4Material("C8H8_Demo", c8h8Density, 2);
    c8h8->AddElement(nist->FindOrBuildElement("C"), 8);
    c8h8->AddElement(nist->FindOrBuildElement("H"), 8);
  }

  // Defining the world volume as a box, as per geant4 convention, and our definition.
  auto* worldBox = new G4Box("World", worldSizeX / 2, worldSizeY / 2, worldSizeZ / 2);
  auto* world = new G4LogicalVolume(worldBox, air, "World");
  // Setting the world volume to be invisible in visualization.
  world->SetVisAttributes(G4VisAttributes::GetInvisible());
  // Placing the world volume at the origin of the coordinate system.
  auto* worldPlacement = new G4PVPlacement(nullptr, {}, world, "World", nullptr, false, 0, true);

  G4cout << "C8H8_Demo density = " << c8h8->GetDensity() / (g / cm3)
         << " g/cm3 (provisional Demo assumption)" << G4endl;
  G4cout << "World: " << worldSizeX / mm << " x " << worldSizeY / mm << " x "
         << worldSizeZ / mm << " mm, material " << air->GetName() << G4endl;

  // TODO: Reduce number of lambda functions and simplify the code structure for better readability.
  G4double zFront = 0.;
  const auto describeLayer = [&zFront](const G4String& name, const G4Material* material,
                                     G4double thickness, G4int placements) {
    G4cout << name << ": " << material->GetName() << ", z = " << zFront / mm
           << " to " << (zFront + thickness) / mm << " mm"
           << ", thickness " << thickness / mm << " mm, placements " << placements << G4endl;
  };
  const auto placeLayer = [&](const G4String& name, G4Material* material, G4double thickness,
                              G4bool segmented, const G4Colour& colour) {
    const auto width = segmented ? cellSizeX : detectorSizeX;
    const auto height = segmented ? cellSizeY : detectorSizeY;
    auto* solid = new G4Box(name, width / 2, height / 2, thickness / 2);
    auto* logical = new G4LogicalVolume(solid, material, name);
    logical->SetVisAttributes(G4VisAttributes(colour));
    const auto zCenter = zFront + thickness / 2;

    if (segmented) {
      for (G4int iy = 0; iy < ny; ++iy) {
        for (G4int ix = 0; ix < nx; ++ix) {
          new G4PVPlacement(nullptr, {CellCenterX(ix), CellCenterY(iy), zCenter}, logical,
                            name, world, false, CellId(ix, iy), true);
        }
      }
    } else {
      new G4PVPlacement(nullptr, {0., 0., zCenter}, logical, name, world, false, 0, true);
    }

    describeLayer(name, material, thickness, segmented ? cellCount : 1);
    zFront += thickness;
    return logical;
  };

  // Placing each detector layer in the world volume.

  // SPD layer, segmented into cells, placed at the front of the detector; then air gap.
  spd_ = placeLayer("SPD", c8h8, spdThickness, true, {0.22, 0.48, 0.91});
  describeLayer("AirGap1", air, airGap1Thickness, 0);
  zFront += airGap1Thickness;

  // Lead converter layer, not segmented, placed at the front of the detector; then air gap.
  converter_ = placeLayer("LeadConverter", lead, converterThickness, false, {0.42, 0.44, 0.50});
  describeLayer("AirGap2", air, airGap2Thickness, 0);
  zFront += airGap2Thickness;

  // Pre-shower layer, segmented into cells; then absorber and active layers.
  // TODO: Modify to allow placing more absorber and active layers, as per the real detector design.
  ps_ = placeLayer("PS", c8h8, psThickness, true, {0.97, 0.66, 0.21});
  absorber_ = placeLayer("EcalAbsorber", lead, absorberThickness, false, {0.67, 0.69, 0.73});
  ecalActive_ = placeLayer("EcalActive", c8h8, ecalActiveThickness, true, {0.23, 0.66, 0.39});

  // Printing the overall detector dimensions and cell configuration for verification.
  G4cout << "Detector: " << detectorSizeX / mm << " x " << detectorSizeY / mm
         << " x " << zFront / mm << " mm, " << nx << " x " << ny << " cells per active layer"
         << G4endl;

  return worldPlacement;
}
