#ifndef CALO_PRIMARY_GENERATOR_ACTION_HH
#define CALO_PRIMARY_GENERATOR_ACTION_HH

#include <memory>

#include "G4VUserPrimaryGeneratorAction.hh"

class G4ParticleGun;

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
  PrimaryGeneratorAction();
  ~PrimaryGeneratorAction() override;
  void GeneratePrimaries(G4Event* event) override;

private:
  std::unique_ptr<G4ParticleGun> gun_;
};

#endif
