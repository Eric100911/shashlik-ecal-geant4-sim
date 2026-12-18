#ifndef CALO_PRIMARY_GENERATOR_ACTION_HH
#define CALO_PRIMARY_GENERATOR_ACTION_HH

#include <memory>

#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"

class G4GenericMessenger;
class G4ParticleGun;

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
  PrimaryGeneratorAction();
  ~PrimaryGeneratorAction() override;
  void GeneratePrimaries(G4Event* event) override;

private:
  void SetTotalEnergy(G4double energy);
  std::unique_ptr<G4ParticleGun> gun_;
  G4bool uniformFace_ = false;
  G4double maxTheta_ = 0.;
  std::unique_ptr<G4GenericMessenger> messenger_;
};

#endif
