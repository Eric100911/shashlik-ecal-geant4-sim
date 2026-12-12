#include "EventAction.hh"

#include <algorithm>
#include <numeric>
#include <stdexcept>

#include "DetectorConfig.hh"
#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "RunAction.hh"

EventAction::EventAction()
    : spdMeV_(DetectorConfig::cellCount), psMeV_(DetectorConfig::cellCount),
      ecalMeV_(DetectorConfig::cellCount)
{}

void EventAction::BeginOfEventAction(const G4Event*)
{
  std::fill(spdMeV_.begin(), spdMeV_.end(), 0.);
  std::fill(psMeV_.begin(), psMeV_.end(), 0.);
  std::fill(ecalMeV_.begin(), ecalMeV_.end(), 0.);
  converterMeV_ = 0.;
  absorberMeV_ = 0.;
}

void EventAction::EndOfEventAction(const G4Event* event)
{
  // Truth comes from the event after the gun has generated the primary vertex.
  const auto* vertex = event->GetPrimaryVertex();
  const auto* primary = vertex->GetPrimary();
  const auto& direction = primary->GetMomentumDirection();
  const auto* run = G4RunManager::GetRunManager()->GetCurrentRun();

  auto* analysis = G4AnalysisManager::Instance();
  analysis->FillNtupleIColumn(RunAction::RunId, run->GetRunID());
  analysis->FillNtupleIColumn(RunAction::EventId, event->GetEventID());
  analysis->FillNtupleIColumn(RunAction::PdgId, primary->GetPDGcode());
  analysis->FillNtupleDColumn(RunAction::KineticEnergy, primary->GetKineticEnergy() / MeV);
  analysis->FillNtupleDColumn(RunAction::GenX, vertex->GetX0() / mm);
  analysis->FillNtupleDColumn(RunAction::GenY, vertex->GetY0() / mm);
  analysis->FillNtupleDColumn(RunAction::GenZ, vertex->GetZ0() / mm);
  analysis->FillNtupleDColumn(RunAction::DirX, direction.x());
  analysis->FillNtupleDColumn(RunAction::DirY, direction.y());
  analysis->FillNtupleDColumn(RunAction::DirZ, direction.z());

  analysis->FillNtupleDColumn(RunAction::SpdTotal,
                              std::accumulate(spdMeV_.begin(), spdMeV_.end(), 0.));
  analysis->FillNtupleDColumn(RunAction::PsTotal,
                              std::accumulate(psMeV_.begin(), psMeV_.end(), 0.));
  analysis->FillNtupleDColumn(RunAction::EcalTotal,
                              std::accumulate(ecalMeV_.begin(), ecalMeV_.end(), 0.));
  analysis->FillNtupleDColumn(RunAction::ConverterEdep, converterMeV_);
  analysis->FillNtupleDColumn(RunAction::AbsorberEdep, absorberMeV_);

  // The vector columns are read from the bound buffers when this row is added.
  if (!analysis->AddNtupleRow()) {
    throw std::runtime_error("Could not add an event to the ROOT ntuple");
  }
}

void EventAction::AddSpd(G4int cell, G4double energy)
{
  spdMeV_.at(cell) += energy / MeV;
}

void EventAction::AddPs(G4int cell, G4double energy)
{
  psMeV_.at(cell) += energy / MeV;
}

void EventAction::AddEcal(G4int cell, G4double energy)
{
  ecalMeV_.at(cell) += energy / MeV;
}

void EventAction::AddConverter(G4double energy)
{
  converterMeV_ += energy / MeV;
}

void EventAction::AddAbsorber(G4double energy)
{
  absorberMeV_ += energy / MeV;
}
