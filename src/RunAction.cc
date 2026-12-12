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

void WriteCellMapping(const fs::path& path)
{
  using namespace DetectorConfig;
  std::ostringstream csv;
  csv.imbue(std::locale::classic());
  csv << std::setprecision(15) << "cell_id,ix,iy,x_center_mm,y_center_mm\n";
  for (G4int iy = 0; iy < ny; ++iy) {
    for (G4int ix = 0; ix < nx; ++ix) {
      csv << CellId(ix, iy) << ',' << ix << ',' << iy << ','
          << CellCenterX(ix) / mm << ',' << CellCenterY(iy) / mm << '\n';
    }
  }

  if (fs::exists(path)) {
    std::ifstream existing(path);
    std::ostringstream contents;
    contents << existing.rdbuf();
    if (existing && contents.str() == csv.str()) {
      return;
    }
    throw std::runtime_error("Existing mapping differs from this geometry: " + path.string()
                             + ". Set /analysis/setFileName to a new output directory.");
  }
  std::ofstream output(path);
  output << csv.str();
  output.close();
  if (!output) {
    throw std::runtime_error("Could not write cell mapping: " + path.string());
  }
}

}  // namespace

RunAction::RunAction(EventAction& eventAction)
{
  auto* analysis = G4AnalysisManager::Instance();
  analysis->SetDefaultFileType("root");
  analysis->SetFileName("output/phase1/interactive");
  analysis->SetVerboseLevel(1);
  analysis->CreateNtuple("events", "Primary truth and raw energy deposits");
  analysis->CreateNtupleIColumn("run_id");
  analysis->CreateNtupleIColumn("event_id");
  analysis->CreateNtupleIColumn("gen_pdgid");
  analysis->CreateNtupleDColumn("gen_kinetic_energy_MeV");
  analysis->CreateNtupleDColumn("gen_x_mm");
  analysis->CreateNtupleDColumn("gen_y_mm");
  analysis->CreateNtupleDColumn("gen_z_mm");
  analysis->CreateNtupleDColumn("gen_dir_x");
  analysis->CreateNtupleDColumn("gen_dir_y");
  analysis->CreateNtupleDColumn("gen_dir_z");
  analysis->CreateNtupleDColumn("spd_edep_MeV", eventAction.spdMeV_);
  analysis->CreateNtupleDColumn("ps_edep_MeV", eventAction.psMeV_);
  analysis->CreateNtupleDColumn("ecal_edep_MeV", eventAction.ecalMeV_);
  analysis->CreateNtupleDColumn("spd_total_MeV");
  analysis->CreateNtupleDColumn("ps_total_MeV");
  analysis->CreateNtupleDColumn("ecal_total_MeV");
  analysis->CreateNtupleDColumn("converter_edep_MeV");
  analysis->CreateNtupleDColumn("absorber_edep_MeV");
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
  WriteCellMapping(prefix.parent_path() / "cell_geometry.csv");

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
