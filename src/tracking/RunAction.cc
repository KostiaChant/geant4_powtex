#include "tracking/RunAction.hh"
#include "primary/PrimaryGenerator.hh"

#include "G4ios.hh"

RunAction::RunAction(const PrimaryGenerator& generator)
  : fGenerator(generator), fNeutronsReadBeforeRun(0)
{ }

void RunAction::BeginOfRunAction(const G4Run*)
{
  fNeutronsReadBeforeRun = fGenerator.GetNeutronsRead();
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
  if (last == total && total > 0) {
    G4cout << "All neutrons of the input file are simulated. A further /run/beamOn"
           << " simulates nothing until the input file is set again." << G4endl;
  }

  fGenerator.UpdateBeamOnDefault();
}
