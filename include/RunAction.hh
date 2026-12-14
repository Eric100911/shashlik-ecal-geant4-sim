#ifndef CALO_RUN_ACTION_HH
#define CALO_RUN_ACTION_HH

#include "G4GenericMessenger.hh"
#include "G4UserRunAction.hh"
#include "globals.hh"

class EventAction;

class RunAction : public G4UserRunAction {
public:
  // The IDs follow the booking order in RunAction's constructor.
  enum Column {
    RunId, EventId, PdgId, TotalEnergy, KineticEnergy, Px, Py, Pz, GenX, GenY, GenZ,
    ConverterEdep, AbsorberEdep
  };

  explicit RunAction(EventAction& eventAction);
  void BeginOfRunAction(const G4Run* run) override;
  void EndOfRunAction(const G4Run* run) override;

private:
  void SetSeeds(G4int first, G4int second);
  void WriteMetadata(const G4Run* run);

  G4String fileBase_;
  G4String date_ = "unspecified";
  long seeds_[3] = {0, 0, 0};
  G4GenericMessenger production_{this, "/production/", "Run provenance"};
};

#endif
