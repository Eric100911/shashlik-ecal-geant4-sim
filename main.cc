#include <exception>
#include <memory>

#include "ActionInitialization.hh"
#include "DetectorConstruction.hh"
#include "FTFP_BERT.hh"
#include "G4RunManager.hh"
#include "G4RunManagerFactory.hh"
#include "G4SystemOfUnits.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"
#include "G4ios.hh"

int main(int argc, char** argv)
{
  if (argc > 2) {
    G4cerr << "Usage: " << argv[0] << " [macro.mac]" << G4endl;
    return 1;
  }

  std::unique_ptr<G4UIExecutive> ui;
  if (argc == 1) {
    ui = std::make_unique<G4UIExecutive>(argc, argv);
  }

  // SerialOnly keeps the event and ROOT file lifecycle in one thread.
  std::unique_ptr<G4RunManager> runManager(
      G4RunManagerFactory::CreateRunManager(G4RunManagerType::SerialOnly));
  auto* detector = new DetectorConstruction;
  runManager->SetUserInitialization(detector);
  auto* physics = new FTFP_BERT;
  runManager->SetUserInitialization(physics);
  runManager->SetUserInitialization(new ActionInitialization(detector));
  G4cout << "Physics list: FTFP_BERT, default production cut = "
         << physics->GetDefaultCutValue() / mm << " mm, serial run manager" << G4endl;

  // Initializing the visualization manager also registers file-based drivers for batch jobs.
  auto vis = std::make_unique<G4VisExecutive>(argc, argv);
  vis->Initialize();

  auto* uiManager = G4UImanager::GetUIpointer();
  uiManager->SetMacroSearchPath(".:" CALO_SOURCE_DIR ":" CALO_SOURCE_DIR "/macros");
  uiManager->ParseMacroSearchPath();
  const G4String macro = ui ? "vis.mac" : argv[1];
  try {
    const auto status = uiManager->ApplyCommand("/control/execute " + macro);
    if (status != 0) {
      return 1;
    }
    if (ui) {
      ui->SessionStart();
    }
  } catch (const std::exception& error) {
    G4cerr << error.what() << G4endl;
    return 1;
  }
}
