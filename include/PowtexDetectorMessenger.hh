//******************************************************************************
// PowtexDetectorMessenger.hh
//
// UI command interface for enabling/disabling optional detector components.
//
// COMMAND STRUCTURE:
//   /powtex/detector/             - detector configuration directory
//   /powtex/detector/enableEndcap - turn the SUMO endcaps on/off
//
// Usage in a macro (before /run/beamOn):
//   /powtex/detector/enableEndcap both     # frontal | rear | both | none
//
// The messenger only parses the command; PowtexConstruction::SetEndcapsEnabled
// applies the flags and schedules the geometry rebuild needed because
// Powtex.cc calls runManager->Initialize() before executing the macro.
//******************************************************************************
#ifndef PowtexDetectorMessenger_h
#define PowtexDetectorMessenger_h 1

#include "G4UImessenger.hh"

class G4UIcommand;
class G4UIdirectory;
class G4UIcmdWithAString;
class PowtexConstruction;

class PowtexDetectorMessenger : public G4UImessenger
{
  public:
    explicit PowtexDetectorMessenger(PowtexConstruction* construction);
    ~PowtexDetectorMessenger() override;

    void SetNewValue(G4UIcommand* command, G4String newValue) override;

  private:
    PowtexConstruction* fConstruction;

    G4UIdirectory* fDetectorDirectory;     // /powtex/detector/
    G4UIcmdWithAString* fEnableEndcapCmd;   // /powtex/detector/enableEndcap
};

#endif
