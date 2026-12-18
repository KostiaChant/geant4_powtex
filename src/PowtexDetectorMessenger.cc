//******************************************************************************
// PowtexDetectorMessenger.cc
//******************************************************************************
#include "PowtexDetectorMessenger.hh"

#include "PowtexConstruction.hh"

#include "G4UIcmdWithABool.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcommand.hh"
#include "G4UIcommandStatus.hh"
#include "G4UIdirectory.hh"
#include "G4UIparameter.hh"
#include "G4Tokenizer.hh"
#include "G4ios.hh"

namespace {
// Adds a non-negative integer parameter to a command.
void AddCountParameter(G4UIcommand* command, const char* name, const char* guidance)
{
  auto* parameter = new G4UIparameter(name, 'i', false);
  parameter->SetGuidance(guidance);
  parameter->SetParameterRange((G4String(name) + " >= 0").c_str());
  command->SetParameter(parameter);
}

// Window [first, first + count) of Mantle modules or endcap sectors, count 0 = whole ring.
struct Window
{
  G4int first;
  G4int count;
};

// Reads the <first> <count> parameters that follow in the command's value.
Window ReadWindow(G4Tokenizer& next)
{
  Window window;
  window.first = G4UIcommand::ConvertToInt(next());
  window.count = G4UIcommand::ConvertToInt(next());
  return window;
}

// Refuses the command unless the window lies within a ring of ringSize slots.
// Returns true if the window fits.
G4bool CheckWindow(G4UIcommand* command, const G4String& value, const Window& window,
                   G4int ringSize, const char* unit)
{
  if (WindowFitsRing(window.first, window.count, ringSize)) return true;

  const G4int built = (window.count == 0) ? ringSize : window.count;
  G4ExceptionDescription msg;
  msg << command->GetCommandPath() << " " << value << ": " << unit << "s [" << window.first
      << ", " << window.first + built << ") do not fit the ring of " << ringSize << " " << unit
      << "s. first + count must be <= " << ringSize << " (count 0 = the whole ring).";
  command->CommandFailed(fParameterOutOfRange, msg);
  return false;
}
}  // namespace

PowtexDetectorMessenger::PowtexDetectorMessenger(PowtexConstruction* construction)
    : G4UImessenger(),
      fConstruction(construction),
      fDetectorDirectory(nullptr),
      fEnableMantleCmd(nullptr),
      fEnableEndcapCmd(nullptr),
      fMantleModulesCmd(nullptr),
      fEndcapSectorsCmd(nullptr)
{
  // Only the /powtex/detector/ subdirectory is created here; main() in Powtex.cc
  // creates /powtex/.
  fDetectorDirectory = new G4UIdirectory("/powtex/detector/");
  fDetectorDirectory->SetGuidance(
      "Choose which parts of the detector are built. Use before /run/initialize.");

  fEnableMantleCmd = new G4UIcmdWithABool("/powtex/detector/enableMantle", this);
  fEnableMantleCmd->SetGuidance("Build the Mantle detector: true | false.");
  fEnableMantleCmd->SetParameterName("enabled", false);
  fEnableMantleCmd->AvailableForStates(G4State_PreInit);

  fEnableEndcapCmd = new G4UIcmdWithAString("/powtex/detector/enableEndcap", this);
  fEnableEndcapCmd->SetGuidance(
      "Build the SUMO endcap detector(s): frontal | rear | both | none.");
  fEnableEndcapCmd->SetParameterName("which", false);
  fEnableEndcapCmd->SetCandidates("frontal rear both none");
  fEnableEndcapCmd->AvailableForStates(G4State_PreInit);

  fMantleModulesCmd = new G4UIcommand("/powtex/detector/mantleModules", this);
  fMantleModulesCmd->SetGuidance(
      "Build the Mantle modules [first, first + count) of the ring (0-based).\n"
      "count 0 = the whole ring. The built mantle modules keep their place in the full ring,\n"
      "and the recorded sector numbers are absolute.");
  AddCountParameter(fMantleModulesCmd, "first", "first module to build (0-based)");
  AddCountParameter(fMantleModulesCmd, "count", "number of modules, 0 = the whole ring");
  fMantleModulesCmd->AvailableForStates(G4State_PreInit);

  fEndcapSectorsCmd = new G4UIcommand("/powtex/detector/endcapSectors", this);
  fEndcapSectorsCmd->SetGuidance(
      "Build the phi sectors [first, first + count) of an endcap ring (0-based).\n"
      "count 0 = the whole ring. The built sectors keep their place in the full ring,\n"
      "and the recorded sector numbers are absolute.");
  auto* side = new G4UIparameter("which", 's', false);
  side->SetGuidance("endcap the window applies to");
  side->SetParameterCandidates("frontal rear both");
  fEndcapSectorsCmd->SetParameter(side);
  AddCountParameter(fEndcapSectorsCmd, "first", "first sector to build (0-based)");
  AddCountParameter(fEndcapSectorsCmd, "count", "number of sectors, 0 = the whole ring");
  fEndcapSectorsCmd->AvailableForStates(G4State_PreInit);
}

PowtexDetectorMessenger::~PowtexDetectorMessenger()
{
  delete fEndcapSectorsCmd;
  delete fMantleModulesCmd;
  delete fEnableEndcapCmd;
  delete fEnableMantleCmd;
  delete fDetectorDirectory;
}

void PowtexDetectorMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
  if (command == fEnableMantleCmd) {
    const G4bool enabled = G4UIcmdWithABool::GetNewBoolValue(newValue);
    fConstruction->SetMantleEnabled(enabled);
    G4cout << "POWTEX: Mantle " << (enabled ? "enabled" : "disabled") << "." << G4endl;
  } else if (command == fEnableEndcapCmd) {
    const G4bool frontal = (newValue == "frontal" || newValue == "both");
    const G4bool rear = (newValue == "rear" || newValue == "both");
    fConstruction->SetEndcapsEnabled(frontal, rear);
    G4cout << "POWTEX: endcaps set to '" << newValue << "' (frontal=" << frontal
           << ", rear=" << rear << ")." << G4endl;
  } else if (command == fMantleModulesCmd) {
    G4Tokenizer next(newValue);
    const Window window = ReadWindow(next);
    if (!CheckWindow(command, newValue, window, fConstruction->GetMantleModulesCount(),
                     "mantle module")) {
      return;
    }
    fConstruction->SetMantleModuleWindow(window.first, window.count);
    G4cout << "POWTEX: Mantle modules set to first=" << window.first
           << ", count=" << window.count << " (0 = all)." << G4endl;
  } else if (command == fEndcapSectorsCmd) {
    G4Tokenizer next(newValue);
    const G4String which = next();
    const Window window = ReadWindow(next);
    if (!CheckWindow(command, newValue, window, fConstruction->GetEndcapSectorsCount(), "sector")) {
      return;
    }

    if (which != "rear") {
      fConstruction->SetEndcapSectorWindow(EndcapDetectorBuilder::Side::kFrontal,
                                           window.first, window.count);
    }
    if (which != "frontal") {
      fConstruction->SetEndcapSectorWindow(EndcapDetectorBuilder::Side::kRear,
                                           window.first, window.count);
    }
    G4cout << "POWTEX: " << which << " endcap sectors set to first=" << window.first
           << ", count=" << window.count << " (0 = all)." << G4endl;
  }
}
