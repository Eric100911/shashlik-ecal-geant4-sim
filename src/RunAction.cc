#include "RunAction.hh"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>

#include "DetectorConfig.hh"
#include "EventAction.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4ios.hh"

namespace fs = std::filesystem;

namespace {

void WriteMapping(const fs::path& path, const std::string& csv)
{
  if (fs::exists(path)) {
    std::ifstream existing(path);
    std::ostringstream contents;
    contents << existing.rdbuf();
    if (existing && contents.str() == csv) {
      return;
    }
    throw std::runtime_error("Existing mapping differs from this geometry: " + path.string()
                             + ". Set /analysis/setFileName to a new output directory.");
  }
  std::ofstream output(path);
  output << csv;
  output.close();
  if (!output) {
    throw std::runtime_error("Could not write cell mapping: " + path.string());
  }
}

void WriteGeometry(const fs::path& directory)
{
  std::ostringstream cells;
  cells.imbue(std::locale::classic());
  cells << std::setprecision(15) << "cell_id,ix,iy,x_center_mm,y_center_mm\n";
  for (G4int id = 0; id < DetectorConfig::cellCount; ++id) {
    const auto ix = DetectorConfig::CellX(id);
    const auto iy = DetectorConfig::CellY(id);
    cells << id << ',' << ix << ',' << iy << ','
          << DetectorConfig::CellCenterX(ix) / CLHEP::mm << ','
          << DetectorConfig::CellCenterY(iy) / CLHEP::mm << '\n';
  }
  WriteMapping(directory / "cell_geometry.csv", cells.str());

  std::ostringstream layers;
  layers.imbue(std::locale::classic());
  layers << std::setprecision(15) << "layer,active_z_mm,first_voxel_id\n";
  for (G4int layer = 0; layer < DetectorConfig::layerCount; ++layer) {
    layers << layer << ',' << DetectorConfig::EcalActiveCenterZ(layer) / CLHEP::mm
           << ',' << DetectorConfig::VoxelId(layer, 0) << '\n';
  }
  WriteMapping(directory / "layer_geometry.csv", layers.str());
}

}  // namespace

// Question: "analysis->CreateNtupleIColumn/CreateNtupleDColumn"?
RunAction::RunAction(EventAction& eventAction)
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->SetDefaultFileType("root");
  analysis->SetFileName("output/phase2/interactive");
  analysis->SetVerboseLevel(1);
  analysis->CreateNtuple("events", "Primary truth and raw energy deposits");
  analysis->CreateNtupleIColumn("run_id");
  analysis->CreateNtupleIColumn("event_id");
  analysis->CreateNtupleIColumn("GEN_pdgid");
  analysis->CreateNtupleDColumn("GEN_E");
  analysis->CreateNtupleDColumn("GEN_kinetic_E");
  analysis->CreateNtupleDColumn("GEN_px");
  analysis->CreateNtupleDColumn("GEN_py");
  analysis->CreateNtupleDColumn("GEN_pz");
  analysis->CreateNtupleDColumn("GEN_x_init");
  analysis->CreateNtupleDColumn("GEN_y_init");
  analysis->CreateNtupleDColumn("GEN_z_init");
  analysis->CreateNtupleDColumn("RAW_Converter_Energy");
  analysis->CreateNtupleDColumn("RAW_Absorber_Energy");
  analysis->CreateNtupleDColumn("RAW_SPD_Energy", eventAction.spdMeV_);
  analysis->CreateNtupleDColumn("RAW_PS_Energy", eventAction.psMeV_);
  analysis->CreateNtupleDColumn("RAW_ECAL_Energy", eventAction.ecalMeV_);
  analysis->CreateNtupleIColumn("GEN_decay_pdgid", eventAction.decayPdgId_);
  analysis->CreateNtupleDColumn("GEN_decay_E", eventAction.decayEnergy_);
  analysis->CreateNtupleDColumn("GEN_decay_px", eventAction.decayPx_);
  analysis->CreateNtupleDColumn("GEN_decay_py", eventAction.decayPy_);
  analysis->CreateNtupleDColumn("GEN_decay_pz", eventAction.decayPz_);
  analysis->FinishNtuple();
}

void RunAction::BeginOfRunAction(const G4Run* run)
{
  auto* analysis = G4AnalysisManager::Instance();
  fileBase_ = analysis->GetFileName();
  fs::path prefix(std::string(fileBase_.c_str()));
  if (prefix.extension() == ".root") {
    prefix.replace_extension();
  }
  if (!prefix.parent_path().empty()) {
    fs::create_directories(prefix.parent_path());
  }
  WriteGeometry(prefix.parent_path());

  const auto stem = prefix.string() + "_run" + std::to_string(run->GetRunID());
  auto fileName = stem + ".root";
  for (unsigned suffix = 1; fs::exists(fileName); ++suffix) {
    fileName = stem + "_" + std::to_string(suffix) + ".root";
  }
  if (!analysis->OpenFile(fileName)) {
    throw std::runtime_error("Could not open ROOT output: " + fileName);
  }
}

void RunAction::EndOfRunAction(const G4Run*)
{
  auto* analysis = G4AnalysisManager::Instance();
  const auto wrote = analysis->Write();
  const auto closed = analysis->CloseFile();
  analysis->SetFileName(fileBase_);
  if (!wrote || !closed) {
    throw std::runtime_error("Could not finish writing the ROOT output");
  }
}
