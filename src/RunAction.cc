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
#include "G4Material.hh"
#include "G4Run.hh"
#include "G4Version.hh"
#include "Randomize.hh"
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
  for (G4int id = 0; id < DetectorConfig::CellCount(); ++id) {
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

  analysis->CreateNtuple("metadata", "Run configuration");
  for (const auto* name : {"detector_version", "production_date", "git_commit", "geant4_version",
                           "physics_list", "world_material", "active_material"}) {
    analysis->CreateNtupleSColumn(name);
  }
  for (const auto* name : {"run_id", "nx", "ny", "layer_count", "random_seed_1", "random_seed_2"}) {
    analysis->CreateNtupleIColumn(name);
  }
  for (const auto* name : {"world_x_mm", "world_y_mm", "world_z_mm", "cell_size_x_mm",
                           "cell_size_y_mm", "spd_thickness_mm", "gap_thickness_mm",
                           "converter_thickness_mm", "ps_thickness_mm", "absorber_thickness_mm",
                           "active_thickness_mm", "c8h8_density_g_cm3", "converter_X0",
                           "absorber_X0", "active_X0", "ecal_X0"}) {
    analysis->CreateNtupleDColumn(name);
  }
  analysis->FinishNtuple();

  production_.DeclareProperty("date", date_).SetStates(G4State_Idle);
  production_.DeclareMethod("seeds", &RunAction::SetSeeds, "Set and record both seeds for this run")
      .SetStates(G4State_Idle);
}

void RunAction::SetSeeds(G4int first, G4int second)
{
  if (first <= 0 || second <= 0) {
    throw std::invalid_argument("Production seeds must be positive");
  }
  seeds_[0] = first;
  seeds_[1] = second;
  G4Random::setTheSeeds(seeds_);
}

void RunAction::WriteMetadata(const G4Run* run)
{
  constexpr G4int table = 1;
  auto* analysis = G4AnalysisManager::Instance();
  G4int column = 0;
  analysis->FillNtupleSColumn(table, column++, DetectorConfig::version);
  analysis->FillNtupleSColumn(table, column++, date_);
  analysis->FillNtupleSColumn(table, column++, CALO_REVISION);
  analysis->FillNtupleSColumn(table, column++, G4Version);
  analysis->FillNtupleSColumn(table, column++, "FTFP_BERT");
  analysis->FillNtupleSColumn(table, column++, DetectorConfig::worldMaterial);
  analysis->FillNtupleSColumn(table, column++, DetectorConfig::activeMaterial);
  analysis->FillNtupleIColumn(table, column++, run->GetRunID());
  analysis->FillNtupleIColumn(table, column++, DetectorConfig::nx);
  analysis->FillNtupleIColumn(table, column++, DetectorConfig::ny);
  analysis->FillNtupleIColumn(table, column++, DetectorConfig::layerCount);
  analysis->FillNtupleIColumn(table, column++, seeds_[0]);
  analysis->FillNtupleIColumn(table, column++, seeds_[1]);
  for (auto length : {DetectorConfig::worldSizeX, DetectorConfig::worldSizeY,
                      DetectorConfig::worldSizeZ, DetectorConfig::cellSizeX,
                      DetectorConfig::cellSizeY, DetectorConfig::spdThickness,
                      DetectorConfig::vacuumGapThickness, DetectorConfig::converterThickness,
                      DetectorConfig::psThickness, DetectorConfig::absorberThickness,
                      DetectorConfig::ecalActiveThickness}) {
    analysis->FillNtupleDColumn(table, column++, length / CLHEP::mm);
  }
  const auto* active = G4Material::GetMaterial(DetectorConfig::activeMaterial);
  const auto* lead = G4Material::GetMaterial("G4_Pb");
  const auto absorber = DetectorConfig::layerCount * DetectorConfig::absorberThickness / lead->GetRadlen();
  const auto scint = DetectorConfig::layerCount * DetectorConfig::ecalActiveThickness / active->GetRadlen();
  analysis->FillNtupleDColumn(table, column++, active->GetDensity() / (CLHEP::g / CLHEP::cm3));
  analysis->FillNtupleDColumn(table, column++, DetectorConfig::converterThickness / lead->GetRadlen());
  analysis->FillNtupleDColumn(table, column++, absorber);
  analysis->FillNtupleDColumn(table, column++, scint);
  analysis->FillNtupleDColumn(table, column++, absorber + scint);
  if (!analysis->AddNtupleRow(table)) {
    throw std::runtime_error("Could not write run metadata");
  }
}

void RunAction::BeginOfRunAction(const G4Run* run)
{
  auto* analysis = G4AnalysisManager::Instance();
  fileBase_ = analysis->GetFileName();
  fs::path prefix(std::string(fileBase_.c_str()));
  const bool explicitName = prefix.extension() == ".root";
  if (explicitName) {
    prefix.replace_extension();
  }
  if (!prefix.parent_path().empty()) {
    fs::create_directories(prefix.parent_path());
  }
  WriteGeometry(prefix.parent_path());

  // Production macros supply a complete name. Keep run suffixes for legacy prefixes.
  auto stem = prefix.string();
  if (!explicitName || run->GetRunID() != 0) {
    stem += "_run" + std::to_string(run->GetRunID());
  }
  auto fileName = stem + ".root";
  for (unsigned suffix = 1; fs::exists(fileName); ++suffix) {
    fileName = stem + "_" + std::to_string(suffix) + ".root";
  }
  if (!analysis->OpenFile(fileName)) {
    throw std::runtime_error("Could not open ROOT output: " + fileName);
  }
  WriteMetadata(run);
}

void RunAction::EndOfRunAction(const G4Run*)
{
  auto* analysis = G4AnalysisManager::Instance();
  const auto wrote = analysis->Write();
  const auto closed = analysis->CloseFile();
  analysis->SetFileName(fileBase_);
  seeds_[0] = seeds_[1] = 0;
  if (!wrote || !closed) {
    throw std::runtime_error("Could not finish writing the ROOT output");
  }
}
