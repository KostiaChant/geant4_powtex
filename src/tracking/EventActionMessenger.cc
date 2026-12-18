//******************************************************************************
// EventActionMessenger.cc
//******************************************************************************
#include "tracking/EventActionMessenger.hh"

#include "tracking/EventAction.hh"

#include "G4UIcmdWithAnInteger.hh"
#include "G4UIdirectory.hh"

EventActionMessenger::EventActionMessenger(EventAction* eventAction)
    : G4UImessenger(),
      fEventAction(eventAction),
      fVisDirectory(nullptr),
      fDetectedToDrawCmd(nullptr)
{
  // Only the /powtex/vis/ subdirectory is created here; main() in Powtex.cc creates /powtex/.
  fVisDirectory = new G4UIdirectory("/powtex/vis/");
  fVisDirectory->SetGuidance("Visualization controls.");

  fDetectedToDrawCmd = new G4UIcmdWithAnInteger("/powtex/vis/detectedToDraw", this);
  fDetectedToDrawCmd->SetGuidance(
      "End each run after N detected neutrons and keep their events for drawing.\n"
      "Use with /vis/drawOnlyToBeKeptEvents and a bare /run/beamOn. 0 = no limit.");
  fDetectedToDrawCmd->SetParameterName("N", false);
  fDetectedToDrawCmd->SetRange("N >= 0");
  fDetectedToDrawCmd->AvailableForStates(G4State_Idle);
}

EventActionMessenger::~EventActionMessenger()
{
  delete fDetectedToDrawCmd;
  delete fVisDirectory;
}

void EventActionMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
  if (command == fDetectedToDrawCmd) {
    fEventAction->SetDetectedToDraw(G4UIcmdWithAnInteger::GetNewIntValue(newValue));
  }
}
