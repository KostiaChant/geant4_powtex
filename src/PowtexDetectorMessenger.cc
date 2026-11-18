//******************************************************************************
// PowtexDetectorMessenger.cc
//******************************************************************************
#include "PowtexDetectorMessenger.hh"

#include "PowtexConstruction.hh"

#include "G4UIcmdWithAString.hh"
#include "G4UIdirectory.hh"
#include "G4ios.hh"

PowtexDetectorMessenger::PowtexDetectorMessenger(PowtexConstruction* construction)
    : G4UImessenger(),
      fConstruction(construction),
      fDetectorDirectory(nullptr),
      fEnableEndcapCmd(nullptr)
{
  // Only the /powtex/detector/ subdirectory is created here; the parent
  // /powtex/ node is provided by PrimaryGeneratorMessenger (avoids a duplicate).
  fDetectorDirectory = new G4UIdirectory("/powtex/detector/");
  fDetectorDirectory->SetGuidance("Detector configuration controls.");

  fEnableEndcapCmd = new G4UIcmdWithAString("/powtex/detector/enableEndcap", this);
  fEnableEndcapCmd->SetGuidance(
      "Enable the SUMO endcap detector(s): frontal | rear | both | none.\n"
      "Forces a geometry rebuild on the next /run/beamOn.");
  fEnableEndcapCmd->SetParameterName("which", false);
  fEnableEndcapCmd->SetCandidates("frontal rear both none");
  fEnableEndcapCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
}

PowtexDetectorMessenger::~PowtexDetectorMessenger()
{
  delete fEnableEndcapCmd;
  delete fDetectorDirectory;
}

void PowtexDetectorMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
  if (command != fEnableEndcapCmd) {
    return;
  }

  const G4bool frontal = (newValue == "frontal" || newValue == "both");
  const G4bool rear = (newValue == "rear" || newValue == "both");

  // Schedules the geometry rebuild itself if the flags actually change.
  fConstruction->SetEndcapsEnabled(frontal, rear);

  G4cout << "POWTEX: endcaps set to '" << newValue << "' (frontal=" << frontal
         << ", rear=" << rear << ")." << G4endl;
}
