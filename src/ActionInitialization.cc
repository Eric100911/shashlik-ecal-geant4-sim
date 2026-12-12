#include "ActionInitialization.hh"

#include "EventAction.hh"
#include "PrimaryGeneratorAction.hh"
#include "RunAction.hh"
#include "SteppingAction.hh"

ActionInitialization::ActionInitialization(const DetectorConstruction* detector)
    : detector_(detector)
{}

void ActionInitialization::Build() const
{
  SetUserAction(new PrimaryGeneratorAction);
  auto* eventAction = new EventAction;
  SetUserAction(new RunAction(*eventAction));
  SetUserAction(eventAction);
  SetUserAction(new SteppingAction(detector_, eventAction));
}
