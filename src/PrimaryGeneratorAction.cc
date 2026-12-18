#include "PrimaryGeneratorAction.hh"

#include <cmath>
#include <stdexcept>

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
  messenger_->DeclareMethodWithUnit("totalEnergy", "GeV", &PrimaryGeneratorAction::SetTotalEnergy,
                                    "Set total energy after selecting /gun/particle.")
      .SetStates(G4State_Idle);
  messenger_->DeclareProperty("uniformFace", uniformFace_,
                              "Sample x and y independently on the detector front face at z=0.")
      .SetStates(G4State_Idle);
  auto& angle = messenger_->DeclarePropertyWithUnit(
      "maxTheta", "rad", maxTheta_, "Half-angle of a uniform solid-angle cone about /gun/direction.");
  angle.SetParameterName("theta", false).SetRange("theta >= 0 && theta <= 3.141592653589793");

  gun_->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle(BeamConfig::particle));
  gun_->SetParticleEnergy(BeamConfig::kineticEnergy);
  gun_->SetParticlePosition(BeamConfig::position);
  gun_->SetParticleMomentumDirection(BeamConfig::direction);
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() = default;

void PrimaryGeneratorAction::SetTotalEnergy(G4double energy)
{
  const auto mass = gun_->GetParticleDefinition()->GetPDGMass();
  if (!std::isfinite(energy) || energy < mass) {
    throw std::invalid_argument("Total energy must be finite and at least the particle rest energy");
  }
  gun_->SetParticleEnergy(energy - mass);
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  const auto vertex = gun_->GetParticlePosition();
  if (std::abs(vertex.x()) >= DetectorConfig::worldSizeX / 2. ||
      std::abs(vertex.y()) >= DetectorConfig::worldSizeY / 2. ||
      std::abs(vertex.z()) >= DetectorConfig::worldSizeZ / 2.) {
    throw std::invalid_argument("Gun vertex must be inside the configured world");
  }
  const auto axis = gun_->GetParticleMomentumDirection();
  if (uniformFace_) {
    if (maxTheta_ != 0. || vertex.z() >= 0.) {
      throw std::invalid_argument("uniformFace requires maxTheta=0 and an upstream vertex");
    }
    const auto x = (G4UniformRand() - 0.5) * DetectorConfig::DetectorSizeX();
    const auto y = (G4UniformRand() - 0.5) * DetectorConfig::DetectorSizeY();
    gun_->SetParticleMomentumDirection((G4ThreeVector(x, y, 0.) - vertex).unit());
  } else if (maxTheta_ > 0.) {
    const auto cosTheta = 1. - G4UniformRand() * (1. - std::cos(maxTheta_));
    const auto sinTheta = std::sqrt((1. - cosTheta) * (1. + cosTheta));
    const auto phi = CLHEP::twopi * G4UniformRand();
    G4ThreeVector direction(sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta);
    gun_->SetParticleMomentumDirection(direction.rotateUz(axis));
  }
  gun_->GeneratePrimaryVertex(event);
  // Keep the macro-defined axis fixed across events and runs.
  if (uniformFace_ || maxTheta_ > 0.) {
    gun_->SetParticleMomentumDirection(axis);
  }
}
