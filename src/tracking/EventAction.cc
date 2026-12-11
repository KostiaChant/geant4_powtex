//******************************************************************************
// EventAction.cc
//******************************************************************************
#include "tracking/EventAction.hh"

#include "DetectorConfig.hh"
#include "tracking/EventActionMessenger.hh"
#include "tracking/NeutronEventInformation.hh"
#include "PowtexConstruction.hh"

#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4LogicalVolume.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4ios.hh"

#include <cstdlib>
#include <fstream>

using Side = EndcapDetectorBuilder::Side;

EventAction::EventAction(const PowtexConstruction& construction)
    : fno_segments(construction.GetNoSegments()),
      fmodule_first(construction.GetMantleModuleFirst()),
      fsector_first_frontal(construction.GetEndcapSectorFirst(Side::kFrontal)),
      fsector_first_rear(construction.GetEndcapSectorFirst(Side::kRear)),
      fMessenger(std::make_unique<EventActionMessenger>(this))
{}

EventAction::~EventAction() = default;

void EventAction::BeginOfEventAction(const G4Event* event)
{
  fVoxelVisits.clear();
  // Event IDs restart at 0 in every run, so the count of detected neutrons does too.
  if (event->GetEventID() == 0) fDetectedThisRun = 0;
}

void EventAction::AddGasStep(const G4Step* step)
{
  const G4StepPoint* prepoint = step->GetPreStepPoint();
  const auto [it, firstStepInVoxel] = fVoxelVisits.try_emplace(prepoint->GetPhysicalVolume());
  VoxelVisit& visit = it->second;

  if (firstStepInVoxel) {
    const G4Track* track = step->GetTrack();
    const G4StepPoint* postpoint = step->GetPostStepPoint();
    visit.firstStepEndTime = postpoint->GetGlobalTime();
    visit.firstStepNumber = track->GetCurrentStepNumber();
    visit.firstStepEndPosition = postpoint->GetPosition();
    visit.weight = track->GetWeight();

    // Detector-side tag: 10 for cathode converter, 20 for housing converter.
    const G4String origin = track->GetOriginTouchable()->GetVolume()->GetName();
    visit.converterTag = (origin.find("Converter Cathode") != G4String::npos) ? 10 : 20;
  }
  visit.energyDeposit += step->GetTotalEnergyDeposit();
}

void EventAction::EndOfEventAction(const G4Event* event)
{
  const auto* info = static_cast<const NeutronEventInformation*>(event->GetUserInformation());
  if (info == nullptr || fVoxelVisits.empty()) return;

  // Detection voxel: the largest summed deposit.
  auto detection = fVoxelVisits.cbegin();
  G4double totalDeposit = 0.;
  for (auto it = fVoxelVisits.cbegin(); it != fVoxelVisits.cend(); ++it) {
    totalDeposit += it->second.energyDeposit;
    if (it->second.energyDeposit > detection->second.energyDeposit) detection = it;
  }
  if (detection->second.energyDeposit <= 0.) return;

  G4cout << "Neutron " << info->GetNeutronIndex() << " detected: "
         << fVoxelVisits.size() << " gas voxel(s), deposit in detection voxel "
         << detection->second.energyDeposit / MeV << " MeV, total gas deposit "
         << totalDeposit / MeV << " MeV" << G4endl;

  WriteDetection(detection->first, detection->second, info->GetNeutronIndex());

  if (fDetectedToDraw <= 0) return;
  // Keep the event so that /vis/drawOnlyToBeKeptEvents draws it; after the N-th detected
  // neutron, end the run (a soft abort lets this event finish).
  G4EventManager::GetEventManager()->KeepTheCurrentEvent();
  if (++fDetectedThisRun >= fDetectedToDraw) {
    G4cout << "Detected " << fDetectedThisRun << " neutrons; ending the run." << G4endl;
    G4RunManager::GetRunManager()->AbortRun(true);
  }
}

void EventAction::WriteDetection(const G4VPhysicalVolume* volume,
                                 const VoxelVisit& visit,
                                 G4long neutronIndex) const
{
  const G4String str_vol = volume->GetName();
  const G4String vname = volume->GetLogicalVolume()->GetName();

  G4int detector = 0, type = 0, sector = 0, cassette = 0;

  // Imprint number YY from the physical-volume name av_XX_impr_YY_<logical name>_pv_ZZ.
  const G4int pos3 = str_vol.find("_", 9);
  const G4int imp_no = atoi(str_vol.substr(pos3 + 1, 3).c_str());

  // Voxel fields from the logical-volume name:
  //   GasLayer_MA_S<sss>_W<ww>_P<p>                 Mantle
  //   GasLayer_<EF|ER>_T<N>_C<cc>_S<ss>_W<ww>_P<p>   endcap
  // field("S") is the integer after "_S"; atoi stops at the next '_'.
  auto field = [&](const char* key) {
    return atoi(vname.substr(vname.find(G4String("_") + key) + 2).c_str());
  };
  const G4int strip = field("S");
  const G4int wire = field("W");
  const G4int plane = field("P");  // cathode side (gas bank) 0/1

  // Detector tags as volume-name needles, built once from the shared tag constants so
  // the builders and this decoder cannot drift apart.
  static const G4String mantle_needle = G4String("_") + PowtexDetectorIds::kMantleTag + "_";
  static const G4String frontal_needle =
      G4String("_") + PowtexDetectorIds::kEndcapFrontalTag + "_";
  static const G4String rear_needle = G4String("_") + PowtexDetectorIds::kEndcapRearTag + "_";
  const G4bool is_frontal_endcap = vname.find(frontal_needle) != G4String::npos;
  const G4bool is_rear_endcap = vname.find(rear_needle) != G4String::npos;

  if (vname.find(mantle_needle) != G4String::npos) {  // Mantle
    detector = PowtexDetectorIds::kMantle;
    type = PowtexDetectorIds::kMantleType;
    // Convert the linear imprint index into sector (ring module) and cassette (segment).
    // One module imprint advances the counter (fno_segments + 1) times: once
    // for the module-level call, then once per nested segment assembly, since
    // G4AssemblyVolume::MakeImprint increments the PARENT assembly's counter on
    // each recursion, so (imp_no - 1) % (fno_segments + 1) runs 1..fno_segments for
    // the segments. The counter is local to the build, so add module_first
    // to get the absolute sector.
    sector = (imp_no - 1) / (fno_segments + 1) + fmodule_first;
    cassette = (imp_no - 1) % (fno_segments + 1) - 1;
  } else if (is_frontal_endcap || is_rear_endcap) {  // SUMO endcap
    detector = is_frontal_endcap ? PowtexDetectorIds::kEndcapFrontal
                                 : PowtexDetectorIds::kEndcapRear;
    // One assembly per cassette, imprinted once per slot in that endcap's
    // sector window; the cassette index comes from the name (_C).
    // G4AssemblyVolume's imprint counter is a per-assembly member, so YY runs
    // 1..sector_count_ locally on each side and carries no window offset --
    // add the side's first slot to get the absolute 0-based sector.
    type = field("T");      // type 1..5 of the SUMO module
    cassette = field("C");  // cassette index (0-based)
    sector = imp_no - 1 + (is_rear_endcap ? fsector_first_rear : fsector_first_frontal);
  }
  const long long id =
      PowtexDetectorIds::VoxelId(detector, type, sector, cassette, plane, strip, wire);

  const unsigned long long tof = visit.firstStepEndTime / ns;

  std::ofstream myfile(PowtexDetectorIds::kHitsFile, std::ios::out | std::ios::app);
  // Output columns:
  // tof, stepNo, dd, id, detector, type, sector, cassette, plane, strip, wire, weight,
  // energyDeposit, posX, posY, posZ, neutronIndex
  myfile << tof << "\t" << visit.firstStepNumber << "\t" << visit.converterTag << "\t"
         << id << "\t" << detector << "\t" << type << "\t" << sector << "\t"
         << cassette << "\t" << plane << "\t" << strip << "\t" << wire << "\t"
         << visit.weight << "\t" << visit.energyDeposit << "\t"
         << visit.firstStepEndPosition.x() << "\t" << visit.firstStepEndPosition.y() << "\t"
         << visit.firstStepEndPosition.z() << "\t" << neutronIndex << std::endl;
}
