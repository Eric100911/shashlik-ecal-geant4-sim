#ifndef CALO_DETECTOR_CONSTRUCTION_HH
#define CALO_DETECTOR_CONSTRUCTION_HH

#include "DetectorMessenger.hh"
#include "G4VUserDetectorConstruction.hh"

class G4LogicalVolume;

class DetectorConstruction : public G4VUserDetectorConstruction {
public:
  G4VPhysicalVolume* Construct() override;

  const G4LogicalVolume* Spd() const { return spd_; }
  const G4LogicalVolume* Ps() const { return ps_; }
  const G4LogicalVolume* EcalActive() const { return ecalActive_; }
  const G4LogicalVolume* Converter() const { return converter_; }
  const G4LogicalVolume* Absorber() const { return absorber_; }

private:
  DetectorMessenger messenger_;
  G4LogicalVolume* spd_ = nullptr;
  G4LogicalVolume* ps_ = nullptr;
  G4LogicalVolume* ecalActive_ = nullptr;
  G4LogicalVolume* converter_ = nullptr;
  G4LogicalVolume* absorber_ = nullptr;
};

#endif
