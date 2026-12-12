#ifndef CALO_STEPPING_ACTION_HH
#define CALO_STEPPING_ACTION_HH

#include "G4UserSteppingAction.hh"

class DetectorConstruction;
class EventAction;

class SteppingAction : public G4UserSteppingAction {
public:
  SteppingAction(const DetectorConstruction* detector, EventAction* eventAction);
  void UserSteppingAction(const G4Step* step) override;

private:
  const DetectorConstruction* detector_;
  EventAction* eventAction_;
};

#endif
