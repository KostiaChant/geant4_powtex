//******************************************************************************
// EventAction.cc
//******************************************************************************
#include "tracking/EventAction.hh"

#include "DetectorConfig.hh"
#include "tracking/NeutronEventInformation.hh"
#include "PowtexConstruction.hh"

#include "G4Event.hh"
#include "G4LogicalVolume.hh"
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
      fmodule_first(construction.GetMantelModuleFirst()),
      fsector_first_frontal(construction.GetEndcapSectorFirst(Side::kFrontal)),
      fsector_first_rear(construction.GetEndcapSectorFirst(Side::kRear))
{}

void EventAction::BeginOfEventAction(const G4Event*)
{
  fVoxelVisits.clear();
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
}

void EventAction::WriteDetection(const G4VPhysicalVolume* volume,
                                 const VoxelVisit& visit,
                                 G4long neutronIndex) const
{
  const G4String str_vol = volume->GetName();
  const G4String vname = volume->GetLogicalVolume()->GetName();

  G4int ss_no = 0, imp_no = 0, vox_no = 0, mod_no = 0, seg_no = 0, sec_no = 0, copyS = 0;

  // Parse imprint and voxel ids from volume name tokens.
  G4int pos3 = str_vol.find("_", 9);
  G4String imp_no_str2 = str_vol.substr(pos3 + 1, 3);  // imprint is the segment number
  imp_no = atoi(imp_no_str2);                          // counting starts at 2

  G4int pos5 = str_vol.find_last_of("_");
  G4String imp_no_str3 = str_vol.substr(pos5 + 1, 6);  // voxel number
  vox_no = atoi(imp_no_str3);

  // Endcap volume-name needles, built once from the shared tag constants so
  // the builder and this decoder cannot drift apart.
  static const G4String frontal_needle =
      G4String("_") + PowtexDetectorIds::kEndcapFrontalTag + "_";
  static const G4String rear_needle = G4String("_") + PowtexDetectorIds::kEndcapRearTag + "_";
  const G4bool is_frontal_endcap = str_vol.find(frontal_needle) != G4String::npos;
  const G4bool is_rear_endcap =
      !is_frontal_endcap && str_vol.find(rear_needle) != G4String::npos;

  if (int(str_vol.find("_M_")) > 0) {  // Mantel
    ss_no = PowtexDetectorIds::kMantel;
    // Convert linear imprint index into module and segment ids.
    // One module imprint advances the counter (fno_segments + 1) times: once
    // for the module-level call, then once per nested segment assembly, since
    // G4AssemblyVolume::MakeImprint increments the PARENT assembly's counter on
    // each recursion. The counter is local to the build, so add module_first
    // to get the absolute module number.
    mod_no = abs((imp_no - 1) / (fno_segments + 1)) + 1 + fmodule_first;
    seg_no = (imp_no - 1) % (fno_segments + 1);  // segment number
    sec_no = 1;                                  // this is actually the module number

    // Map quadrant label to local copy index expected by strip/wire mapping.
    if (int(vname.find("TL")) > 0) {
      copyS = 1;
    } else if (int(vname.find("TR")) > 0) {
      copyS = 2;
    } else if (int(vname.find("BL")) > 0) {
      copyS = 3;
    } else if (int(vname.find("BR")) > 0) {
      copyS = 4;
    }
  } else if (is_frontal_endcap || is_rear_endcap) {  // SUMO endcap
    ss_no = is_frontal_endcap ? PowtexDetectorIds::kEndcapFrontal
                              : PowtexDetectorIds::kEndcapRear;

    // Parse module/cassette/strip/wire/side from the gas-voxel logical name:
    //   GasLayer_<EF|ER>_M<N>_K<kk>_S<ss>_W<aa>_C<c>
    auto field = [&](const char* key, int w) {
      return atoi(str_vol.substr(str_vol.find(key) + 2, w).c_str());
    };
    G4int N = field("_M", 1);
    G4int K = field("_K", 2);
    G4int S = field("_S", 2);
    G4int aa = field("_W", 2);
    G4int side = field("_C", 1);

    // One assembly per cassette, imprinted once per slot in that endcap's
    // sector window; the cassette index comes from the name (_K).
    // G4AssemblyVolume's imprint counter is a per-assembly member, so YY runs
    // 1..sector_count_ locally on each side and carries no window offset --
    // add the side's first slot to get the absolute sector.
    mod_no = N;  // SUMO module type 1..5
    seg_no = K;  // cassette index (0-based)
    sec_no = imp_no + (is_rear_endcap ? fsector_first_rear : fsector_first_frontal);
    vox_no = S * 100 + aa;  // strip*100 + wire
    copyS = side;           // cathode side 0/1
  }

  const unsigned long long tof = visit.firstStepEndTime / ns;

  std::ofstream myfile(PowtexDetectorIds::kHitsFile, std::ios::out | std::ios::app);
  // Output columns:
  // tof, stepNo, dd, detType, sector, module, segment, voxel, copyS,
  // weight, energyDeposit, posX, posY, posZ, neutronIndex
  myfile << tof << "\t" << visit.firstStepNumber << "\t" << visit.converterTag << "\t"
         << ss_no << "\t" << sec_no << "\t" << mod_no << "\t" << seg_no << "\t"
         << vox_no << "\t" << copyS << "\t" << visit.weight << "\t"
         << visit.energyDeposit << "\t" << visit.firstStepEndPosition.x() << "\t"
         << visit.firstStepEndPosition.y() << "\t" << visit.firstStepEndPosition.z() << "\t"
         << neutronIndex << std::endl;
}
