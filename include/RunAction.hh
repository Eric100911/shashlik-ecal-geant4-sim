#ifndef CALO_RUN_ACTION_HH
#define CALO_RUN_ACTION_HH

#include "G4UserRunAction.hh"
#include "globals.hh"

class EventAction;

class RunAction : public G4UserRunAction {
public:
  // The IDs follow the booking order in RunAction's constructor.
  enum Column {
    RunId, EventId, PdgId, KineticEnergy, GenX, GenY, GenZ, DirX, DirY, DirZ,
    SpdCells, PsCells, EcalCells, SpdTotal, PsTotal, EcalTotal, ConverterEdep, AbsorberEdep
  };

  explicit RunAction(EventAction& eventAction);
  void BeginOfRunAction(const G4Run* run) override;
  void EndOfRunAction(const G4Run* run) override;

private:
  G4String fileBase_;
};

#endif
