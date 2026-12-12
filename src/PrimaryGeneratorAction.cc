#include "PrimaryGeneratorAction.hh"

#include "DetectorConfig.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"

PrimaryGeneratorAction::PrimaryGeneratorAction()
    : gun_(std::make_unique<G4ParticleGun>(BeamConfig::particlesPerEvent))
{
  gun_->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle(BeamConfig::particle));
  gun_->SetParticleEnergy(BeamConfig::kineticEnergy);
  gun_->SetParticlePosition(BeamConfig::position);
  gun_->SetParticleMomentumDirection(BeamConfig::direction);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() = default;

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  gun_->GeneratePrimaryVertex(event);
}
