#ifndef CALO_EVENT_ACTION_HH
#define CALO_EVENT_ACTION_HH

#include <vector>

#include "G4UserEventAction.hh"
#include "globals.hh"

class G4Track;
class RunAction;

class EventAction : public G4UserEventAction {
public:
  EventAction();

  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event* event) override;

  void AddSpd(G4int cell, G4double energy);
  void AddPs(G4int cell, G4double energy);
  void AddEcal(G4int layer, G4int cell, G4double energy);
  void AddDecayProduct(const G4Track& daughter);
  void AddConverter(G4double energy);
  void AddAbsorber(G4double energy);

private:
  // The analysis manager binds these buffers once and reads them on AddNtupleRow().
  friend class RunAction;
  std::vector<G4double> spdMeV_;
  std::vector<G4double> psMeV_;
  std::vector<G4double> ecalMeV_;
  std::vector<G4int> decayPdgId_;
  std::vector<G4double> decayEnergy_;
  std::vector<G4double> decayPx_;
  std::vector<G4double> decayPy_;
  std::vector<G4double> decayPz_;
  G4double converterMeV_ = 0.;
  G4double absorberMeV_ = 0.;
};

#endif
