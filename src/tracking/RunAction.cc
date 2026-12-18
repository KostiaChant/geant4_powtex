#include "tracking/RunAction.hh"
#include "tracking/EventAction.hh"
#include "primary/PrimaryGenerator.hh"

#include "G4ios.hh"

RunAction::RunAction(const PrimaryGenerator& generator, EventAction& eventAction)
  : fGenerator(generator), fEventAction(eventAction), fNeutronsReadBeforeRun(0)
{ }

void RunAction::BeginOfRunAction(const G4Run*)
{
  fNeutronsReadBeforeRun = fGenerator.GetNeutronsRead();
  fEventAction.ResetDetectedThisRun();
}

void RunAction::EndOfRunAction(const G4Run*)
{
  const G4long first = fNeutronsReadBeforeRun + 1;
  const G4long last = fGenerator.GetNeutronsRead();
  const G4long total = fGenerator.GetNeutronsInFile();

  G4cout << G4endl;
  if (last >= first) {
    G4cout << "This run simulated neutrons " << first << "-" << last << " of " << total
           << " in " << fGenerator.GetInputFilePath() << "." << G4endl;
  } else {
    G4cout << "WARNING: this run simulated no neutrons (" << last << " of " << total
           << " in '" << fGenerator.GetInputFilePath() << "' were already simulated)."
           << G4endl;
  }
  const G4int requested = fEventAction.GetDetectedToDraw();
  const G4int detected = fEventAction.GetDetectedThisRun();
  if (requested > 0 && detected < requested) {
    G4cout << "WARNING: this run detected only " << detected << " of the " << requested
           << " neutrons requested by /powtex/vis/detectedToDraw." << G4endl;
  }
  if (last == total && total > 0) {
    G4cout << "All neutrons of the input file are simulated. A further /run/beamOn"
           << " simulates nothing until the input file is set again." << G4endl;
  }

  fGenerator.UpdateBeamOnDefault();
}
