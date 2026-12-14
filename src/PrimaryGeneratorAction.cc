#include "PrimaryGeneratorAction.hh"

#include <cmath>

#include "DetectorConfig.hh"
#include "G4GenericMessenger.hh"
#include "G4PhysicalConstants.hh"
#include "Randomize.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"

PrimaryGeneratorAction::PrimaryGeneratorAction()
    : gun_(std::make_unique<G4ParticleGun>(BeamConfig::particlesPerEvent)),
      messenger_(std::make_unique<G4GenericMessenger>(this, "/beam/", "Beam divergence"))
{
  auto& angle = messenger_->DeclarePropertyWithUnit(
      "maxTheta", "rad", maxTheta_, "Half-angle of a uniform solid-angle cone about /gun/direction.");
  angle.SetParameterName("theta", false).SetRange("theta >= 0 && theta <= 3.141592653589793");

  gun_->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle(BeamConfig::particle));
  gun_->SetParticleEnergy(BeamConfig::kineticEnergy);
  gun_->SetParticlePosition(BeamConfig::position);
  gun_->SetParticleMomentumDirection(BeamConfig::direction);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() = default;

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  const auto axis = gun_->GetParticleMomentumDirection();
  if (maxTheta_ > 0.) {
    const auto cosTheta = 1. - G4UniformRand() * (1. - std::cos(maxTheta_));
    const auto sinTheta = std::sqrt((1. - cosTheta) * (1. + cosTheta));
    const auto phi = CLHEP::twopi * G4UniformRand();
    G4ThreeVector direction(sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta);
    gun_->SetParticleMomentumDirection(direction.rotateUz(axis));
  }
  gun_->GeneratePrimaryVertex(event);
  // Keep the macro-defined axis fixed across events and runs.
  if (maxTheta_ > 0.) {
    gun_->SetParticleMomentumDirection(axis);
  }
}
