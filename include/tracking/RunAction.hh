//
// RunAction - reports which neutrons of the input file a run simulated
//
// Runs continue through the input file, so a run that simulates fewer neutrons than
// expected (an old macro still saying /run/beamOn 1, or the end of the file) is
// visible at the end of every run. With /powtex/vis/detectedToDraw N set, it also warns
// when a run ended (input file or /run/beamOn count exhausted) before N neutrons were
// detected.
//
#ifndef RunAction_h
#define RunAction_h 1

#include "G4UserRunAction.hh"
#include "globals.hh"

class EventAction;
class PrimaryGenerator;

class RunAction : public G4UserRunAction
{
public:
  RunAction(const PrimaryGenerator& generator, const EventAction& eventAction);

  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;

private:
  const PrimaryGenerator& fGenerator;
  const EventAction& fEventAction;
  // Neutrons read from the file before this run started
  G4long fNeutronsReadBeforeRun;
};

#endif
