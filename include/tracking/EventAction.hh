//
// EventAction - writes one output line per detected neutron
//
// Each event is one neutron. SteppingAction adds the energy that the alpha and the 7Li
// deposit in each gas voxel; at the end of the event the voxel with the largest summed
// deposit is the detection voxel, and one line describing it is appended to
// myfile_info.txt. A neutron whose fragments deposit nothing in the gas writes nothing.
//
// With /powtex/vis/detectedToDraw N (N > 0), each detected event is also kept for the
// visualization (/vis/drawOnlyToBeKeptEvents draws only those), and the run ends after
// the N-th detected neutron.
//
#ifndef EventAction_h
#define EventAction_h 1

#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "globals.hh"

#include <map>
#include <memory>

class EventActionMessenger;
class G4Step;
class G4VPhysicalVolume;
class PowtexConstruction;

class EventAction : public G4UserEventAction
{
public:
  explicit EventAction(const PowtexConstruction& construction);
  ~EventAction() override;

  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;

  // Called by SteppingAction for every step of an alpha or 7Li inside a gas voxel
  void AddGasStep(const G4Step* step);

  // Detected neutrons after which a run ends (0 = no limit); set by /powtex/vis/detectedToDraw
  void SetDetectedToDraw(G4int n) { fDetectedToDraw = n; }
  G4int GetDetectedToDraw() const { return fDetectedToDraw; }
  // Detected neutrons counted in the current run; counted only while a limit is set.
  // RunAction resets the count at the start of every run.
  G4int GetDetectedThisRun() const { return fDetectedThisRun; }
  void ResetDetectedThisRun() { fDetectedThisRun = 0; }

private:
  // One gas voxel's share of the event. The deposit sums every step of the alpha and
  // the 7Li in the voxel; the other fields are taken from the first step a fragment
  // makes in it.
  struct VoxelVisit {
    G4double energyDeposit = 0.;
    G4double firstStepEndTime = 0.;      // global time at the end of the first step
    G4int firstStepNumber = 0;           // the fragment's step number of its first step here
    G4ThreeVector firstStepEndPosition;  // position at the end of the first step
    G4int converterTag = 0;        // 10: cathode converter, 20: housing converter
    G4double weight = 0.;
  };

  // Writes the line for the detection voxel
  void WriteDetection(const G4VPhysicalVolume* volume, const VoxelVisit& visit,
                      G4long neutronIndex) const;

  // Keyed by physical volume: MakeImprint creates one per placed voxel, so the
  // pointer identifies the voxel.
  std::map<const G4VPhysicalVolume*, VoxelVisit> fVoxelVisits;

  // Number of segments per module in Mantle
  int fno_segments;
  // First ring module the Mantle builds (MantleConfig::module_first). The imprint
  // counter is local to the build, running from 1 however narrow the window is, so the
  // absolute 0-based Mantle sector is the decoded module index plus this.
  int fmodule_first;
  // First ring slot each endcap builds (SumoConfig::sector_first_frontal / _rear).
  // G4AssemblyVolume's imprint counter is per-assembly and therefore local to one side,
  // running 1..sector_count_, so the absolute 0-based sector is imprint - 1 + first.
  int fsector_first_frontal;
  int fsector_first_rear;

  std::unique_ptr<EventActionMessenger> fMessenger;
  G4int fDetectedToDraw = 0;
  G4int fDetectedThisRun = 0;
};

#endif
