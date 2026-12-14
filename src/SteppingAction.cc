#include "SteppingAction.hh"

#include "DetectorConstruction.hh"
#include "EventAction.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4VPhysicalVolume.hh"

SteppingAction::SteppingAction(const DetectorConstruction* detector, EventAction* eventAction)
    : detector_(detector), eventAction_(eventAction)
{}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  // A primary pi0 can decay in flight with no energy deposited in this step.
  const auto* track = step->GetTrack();
  if (track->GetParentID() == 0 && track->GetDefinition()->GetPDGEncoding() == 111) {
    for (const auto* daughter : *step->GetSecondaryInCurrentStep()) {
      const auto* process = daughter->GetCreatorProcess();
      if (process && process->GetProcessType() == fDecay) {
        eventAction_->AddDecayProduct(*daughter);
      }
    }
  }

  const auto energy = step->GetTotalEnergyDeposit();
  if (energy == 0.) {
    return;
  }

  // At a surface the pre-step touchable identifies the volume where the energy was lost.
  const auto& touchable = step->GetPreStepPoint()->GetTouchableHandle();
  const auto* logical = touchable->GetVolume()->GetLogicalVolume();

  if (logical == detector_->Spd()) {
    eventAction_->AddSpd(touchable->GetCopyNumber(), energy);
  } else if (logical == detector_->Ps()) {
    eventAction_->AddPs(touchable->GetCopyNumber(), energy);
  } else if (logical == detector_->EcalActive()) {
    const auto cell = touchable->GetCopyNumber(0);
    const auto layer = touchable->GetCopyNumber(1);
    eventAction_->AddEcal(layer, cell, energy);
  } else if (logical == detector_->Converter()) {
    eventAction_->AddConverter(energy);
  } else if (logical == detector_->Absorber()) {
    eventAction_->AddAbsorber(energy);
  }
}
