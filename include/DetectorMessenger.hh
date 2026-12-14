#ifndef CALO_DETECTOR_MESSENGER_HH
#define CALO_DETECTOR_MESSENGER_HH

#include "G4GenericMessenger.hh"

class DetectorMessenger {
public:
  DetectorMessenger();

private:
  G4GenericMessenger calo_{this, "/calo/", "Detector configuration"};
  G4GenericMessenger world_{this, "/calo/world/", "World"};
  G4GenericMessenger geometry_{this, "/calo/geometry/", "Grid and upstream components"};
  G4GenericMessenger ecal_{this, "/calo/ecal/", "ECAL sampling periods"};
  G4GenericMessenger material_{this, "/calo/material/", "Active material"};
};

#endif
