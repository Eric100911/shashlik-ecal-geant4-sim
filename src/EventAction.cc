#include "EventAction.hh"

#include <algorithm>
#include <stdexcept>

#include "DetectorConfig.hh"
#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4Run.hh"
#include "G4Track.hh"
#include "G4RunManager.hh"
#include "RunAction.hh"

EventAction::EventAction()
    : spdMeV_(DetectorConfig::cellCount), psMeV_(DetectorConfig::cellCount),
      ecalMeV_(DetectorConfig::voxelCount)
{}

void EventAction::BeginOfEventAction(const G4Event*)
{
  std::fill(spdMeV_.begin(), spdMeV_.end(), 0.);
  std::fill(psMeV_.begin(), psMeV_.end(), 0.);
  std::fill(ecalMeV_.begin(), ecalMeV_.end(), 0.);
  decayPdgId_.clear();
  decayEnergy_.clear();
  decayPx_.clear();
  decayPy_.clear();
  decayPz_.clear();
  converterMeV_ = 0.;
  absorberMeV_ = 0.;
}

void EventAction::EndOfEventAction(const G4Event* event)
{
  // Truth comes from the event after the gun has generated the primary vertex.
  const auto* vertex = event->GetPrimaryVertex();
  const auto* primary = vertex->GetPrimary();
  const auto momentum = primary->GetMomentum();
  const auto* run = G4RunManager::GetRunManager()->GetCurrentRun();

  auto* analysis = G4AnalysisManager::Instance();
  analysis->FillNtupleIColumn(RunAction::RunId, run->GetRunID());
  analysis->FillNtupleIColumn(RunAction::EventId, event->GetEventID());
  analysis->FillNtupleIColumn(RunAction::PdgId, primary->GetPDGcode());
  analysis->FillNtupleDColumn(RunAction::TotalEnergy, primary->GetTotalEnergy() / CLHEP::MeV);
  analysis->FillNtupleDColumn(RunAction::Px, momentum.x() / CLHEP::MeV);
  analysis->FillNtupleDColumn(RunAction::Py, momentum.y() / CLHEP::MeV);
  analysis->FillNtupleDColumn(RunAction::Pz, momentum.z() / CLHEP::MeV);
  analysis->FillNtupleDColumn(RunAction::KineticEnergy, primary->GetKineticEnergy() / CLHEP::MeV);
  analysis->FillNtupleDColumn(RunAction::GenX, vertex->GetX0() / CLHEP::mm);
  analysis->FillNtupleDColumn(RunAction::GenY, vertex->GetY0() / CLHEP::mm);
  analysis->FillNtupleDColumn(RunAction::GenZ, vertex->GetZ0() / CLHEP::mm);
  analysis->FillNtupleDColumn(RunAction::ConverterEdep, converterMeV_);
  analysis->FillNtupleDColumn(RunAction::AbsorberEdep, absorberMeV_);

  // The vector columns are read from the bound buffers when this row is added.
  if (!analysis->AddNtupleRow()) {
    throw std::runtime_error("Could not add an event to the ROOT ntuple");
  }
}

void EventAction::AddSpd(G4int cell, G4double energy)
{
  spdMeV_.at(cell) += energy / CLHEP::MeV;
}

void EventAction::AddPs(G4int cell, G4double energy)
{
  psMeV_.at(cell) += energy / CLHEP::MeV;
}

void EventAction::AddEcal(G4int layer, G4int cell, G4double energy)
{
  ecalMeV_.at(DetectorConfig::VoxelId(layer, cell)) += energy / CLHEP::MeV;
}

void EventAction::AddDecayProduct(const G4Track& daughter)
{
  const auto momentum = daughter.GetMomentum();
  decayPdgId_.push_back(daughter.GetDefinition()->GetPDGEncoding());
  decayEnergy_.push_back(daughter.GetTotalEnergy() / CLHEP::MeV);
  decayPx_.push_back(momentum.x() / CLHEP::MeV);
  decayPy_.push_back(momentum.y() / CLHEP::MeV);
  decayPz_.push_back(momentum.z() / CLHEP::MeV);
}

void EventAction::AddConverter(G4double energy)
{
  converterMeV_ += energy / CLHEP::MeV;
}

void EventAction::AddAbsorber(G4double energy)
{
  absorberMeV_ += energy / CLHEP::MeV;
}
