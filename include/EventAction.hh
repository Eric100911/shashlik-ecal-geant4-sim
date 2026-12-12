#ifndef CALO_EVENT_ACTION_HH
#define CALO_EVENT_ACTION_HH

#include <vector>

#include "G4UserEventAction.hh"
#include "globals.hh"

class RunAction;

class EventAction : public G4UserEventAction {
public:
  EventAction();

  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event* event) override;

  void AddSpd(G4int cell, G4double energy);
  void AddPs(G4int cell, G4double energy);
  void AddEcal(G4int cell, G4double energy);
  void AddConverter(G4double energy);
  void AddAbsorber(G4double energy);

private:
  // ROOT holds references to these three vectors, whose sizes stay fixed across events.
  friend class RunAction;
  std::vector<G4double> spdMeV_;
  std::vector<G4double> psMeV_;
  std::vector<G4double> ecalMeV_;
  G4double converterMeV_ = 0.;
  G4double absorberMeV_ = 0.;
};

#endif
