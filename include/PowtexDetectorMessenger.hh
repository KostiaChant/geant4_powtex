//******************************************************************************
// PowtexDetectorMessenger.hh
//
// UI commands that choose which parts of the detector are built.
//
// COMMAND STRUCTURE:
//   /powtex/detector/              - detector configuration directory
//   /powtex/detector/enableMantle  - turn the Mantle on/off
//   /powtex/detector/enableEndcap  - turn the SUMO endcaps on/off
//   /powtex/detector/mantleModules - Mantle modules to build
//   /powtex/detector/endcapSectors - endcap phi sectors to build
//
// Usage in a macro, before /run/initialize (the commands are refused afterwards):
//   /powtex/detector/enableMantle  true          # true | false
//   /powtex/detector/enableEndcap  both          # frontal | rear | both | none
//   /powtex/detector/mantleModules 0 1           # <first> <count>, count 0 = all
//   /powtex/detector/endcapSectors both 0 2      # frontal|rear|both <first> <count>
//
// Without a command, the values in DetectorConfig.hh are built (the full detector).
// A mantle module or endcap sector window that does not fit the ring is refused, so the
// macro stops at that line. Built mantle modules and endcap sectors keep their place in the
// full ring, and the recorded sector numbers are absolute.
//******************************************************************************
#ifndef PowtexDetectorMessenger_h
#define PowtexDetectorMessenger_h 1

#include "G4UImessenger.hh"

class G4UIcommand;
class G4UIdirectory;
class G4UIcmdWithABool;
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

    G4UIdirectory* fDetectorDirectory;      // /powtex/detector/
    G4UIcmdWithABool* fEnableMantleCmd;     // /powtex/detector/enableMantle
    G4UIcmdWithAString* fEnableEndcapCmd;   // /powtex/detector/enableEndcap
    G4UIcommand* fMantleModulesCmd;         // /powtex/detector/mantleModules
    G4UIcommand* fEndcapSectorsCmd;         // /powtex/detector/endcapSectors
};

#endif
