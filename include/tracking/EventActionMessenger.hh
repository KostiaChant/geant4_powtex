//******************************************************************************
// EventActionMessenger.hh
//
// UI command interface for drawing a set number of detected neutrons.
//
// COMMAND STRUCTURE:
//   /powtex/vis/                - visualization controls directory
//   /powtex/vis/detectedToDraw  - end each run after N detected neutrons (0 = no limit)
//
// Usage in a macro (before /run/beamOn):
//   /powtex/vis/detectedToDraw 50
//   /vis/drawOnlyToBeKeptEvents
//   /run/beamOn
//
// The messenger only parses the command; EventAction::SetDetectedToDraw stores the limit.
//******************************************************************************
#ifndef EventActionMessenger_h
#define EventActionMessenger_h 1

#include "G4UImessenger.hh"

class EventAction;
class G4UIcommand;
class G4UIdirectory;
class G4UIcmdWithAnInteger;

class EventActionMessenger : public G4UImessenger
{
  public:
    explicit EventActionMessenger(EventAction* eventAction);
    ~EventActionMessenger() override;

    void SetNewValue(G4UIcommand* command, G4String newValue) override;

  private:
    EventAction* fEventAction;

    G4UIdirectory* fVisDirectory;            // /powtex/vis/
    G4UIcmdWithAnInteger* fDetectedToDrawCmd;  // /powtex/vis/detectedToDraw
};

#endif
