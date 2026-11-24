//
// ============================================================================
// PrimaryGenerator Implementation
// Reads neutron event data from VITESS-generated file and creates G4 vertices
// ============================================================================
//
#include "primary/PrimaryGenerator.hh"
#include "primary/PrimaryGeneratorMessenger.hh"
#include "tracking/NeutronEventInformation.hh"
#include "G4PrimaryParticle.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

#include "G4ios.hh"
#include "G4Event.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4PrimaryVertex.hh"
#include "G4RunManager.hh"
#include "G4UIcommand.hh"
#include "G4UIcommandTree.hh"
#include "G4UImanager.hh"
#include "G4UIparameter.hh"
#include "globals.hh"
#include <sstream>
#include <string>

namespace {

// What one line of the input file holds
enum class InputLine { kNoData, kNeutron, kMalformed };

// INPUT FILE FORMAT (9 columns, space-separated):
//   1. ToF (time-of-flight) in milliseconds
//   2. Lambda (wavelength) in Angstroms
//   3. Weight (statistical weight for this event)
//   4. PosX - position X (sample coordinates, swapped to Z in Geant4)
//   5. PosY - position Y
//   6. PosZ - position Z (beam axis, swapped to X in Geant4)
//   7. DirX - direction X (unit vector)
//   8. DirY - direction Y (unit vector)
//   9. DirZ - direction Z (unit vector)
// Header lines start with '#' (after optional whitespace). A line with fewer than
// 9 values is malformed.
// Counting and reading both use this function, so they agree on what a neutron is.
InputLine ParseInputLine(const std::string& line, G4double data[9])
{
  const auto first = line.find_first_not_of(" \t\r");
  if (first == std::string::npos || line[first] == '#') {
    return InputLine::kNoData;   // blank line or header line
  }
  std::istringstream values(line);
  for (int i = 0; i < 9; ++i) {
    if (!(values >> data[i])) {
      return InputLine::kMalformed;
    }
  }
  return InputLine::kNeutron;
}

G4UIcommand* FindBeamOnCommand()
{
  return G4UImanager::GetUIpointer()->GetTree()->FindPath("/run/beamOn");
}

}  // namespace

//============================================================================
// Constructor: Initialize primary generator and create messenger interface
//============================================================================
PrimaryGenerator::PrimaryGenerator()
: G4VPrimaryGenerator(),
  fInputFilePath(""),                   // Path to VITESS input file
  fInputFileLockedByCommandLine(false), // Flag for command-line lock
  fNeutronsInFile(0),
  fNeutronsRead(0),
  fMessenger(0)                         // UI messenger not yet created
{
  // Create the UI messenger that handles /powtex/source/ commands
  fMessenger = new PrimaryGeneratorMessenger(this);

  if (G4UIcommand* beamOn = FindBeamOnCommand()) {
    beamOn->SetGuidance(
      "POWTEX: one event is one neutron of the input file. Without a number, "
      "simulates ALL neutrons of the input file not yet simulated.");
  }
}

//============================================================================
// Destructor: Clean up messenger
//============================================================================
PrimaryGenerator::~PrimaryGenerator()
{
  delete fMessenger;
}

//============================================================================
// SetInputFilePath - Set input file from macro commands (respects lock)
//============================================================================
// This is called by the PrimaryGeneratorMessenger when user enters:
//   /powtex/source/inputFile <path>
// If command line already set a file, the path stays (file is locked), but reading
// still restarts at the first neutron, so a macro that sets the input file always
// starts from the first neutron.
void PrimaryGenerator::SetInputFilePath(const G4String& filePath)
{
  if (fInputFileLockedByCommandLine) {
    G4cout << "Primary input file is locked by command line override: "
           << fInputFilePath << " (rewinding to its first neutron)" << G4endl;
  } else {
    fInputFilePath = filePath;
    G4cout << "Primary input file set from macro/UI command: "
           << fInputFilePath << G4endl;
  }
  OpenInputFile();
}

//============================================================================
// SetInputFilePathFromCommandLine - Set input file from command line (locks)
//============================================================================
// This is called from PrimaryGeneratorAction when user provides --input-file
// Sets fInputFileLockedByCommandLine to prevent macro override
void PrimaryGenerator::SetInputFilePathFromCommandLine(const G4String& filePath)
{
  fInputFilePath = filePath;
  fInputFileLockedByCommandLine = true;

  G4cout << "Primary input file set from command line: "
         << fInputFilePath << G4endl;
  OpenInputFile();
}

//============================================================================
// OpenInputFile - Open the file at its first neutron and count its neutrons
//============================================================================
void PrimaryGenerator::OpenInputFile()
{
  if (fInputFile.is_open()) {
    fInputFile.close();
  }
  fInputFile.clear();
  fNeutronsInFile = 0;
  fNeutronsRead = 0;

  std::ifstream counter(fInputFilePath);
  if (counter) {
    std::string line;
    G4double data[9];
    G4long lineNumber = 0;
    while (std::getline(counter, line)) {
      ++lineNumber;
      const InputLine kind = ParseInputLine(line, data);
      if (kind == InputLine::kNeutron) {
        ++fNeutronsInFile;
      } else if (kind == InputLine::kMalformed) {
        G4cout << "WARNING: line " << lineNumber << " of " << fInputFilePath
               << " has fewer than 9 values; it is skipped." << G4endl;
      }
    }
    fInputFile.open(fInputFilePath);
    G4cout << "Using primary input file: " << fInputFilePath << " ("
           << fNeutronsInFile << " neutrons)" << G4endl;
  } else {
    G4cout << "ERROR: Unable to open neutron data file: " << fInputFilePath << G4endl;
    G4cout << "Please verify the file exists and is readable." << G4endl;
  }

  G4UImanager::GetUIpointer()->SetAlias(
    ("nNeutrons " + std::to_string(fNeutronsInFile)).c_str());
  UpdateBeamOnDefault();
}

//============================================================================
// UpdateBeamOnDefault - A bare /run/beamOn simulates the rest of the file
//============================================================================
void PrimaryGenerator::UpdateBeamOnDefault() const
{
  G4UIcommand* beamOn = FindBeamOnCommand();
  if (beamOn == nullptr) {
    return;
  }
  // With nothing left the default stays 1, so a bare /run/beamOn still runs one
  // event, in which GeneratePrimaryVertex reports that the file is used up.
  const G4long remaining = fNeutronsInFile - fNeutronsRead;
  beamOn->GetParameter(0)->SetDefaultValue(remaining > 0 ? remaining : G4long(1));
}


//============================================================================
// GeneratePrimaryVertex - Main method called once per G4 event
//============================================================================
// Reads the next neutron of the input file (format: see ParseInputLine) and
// creates its vertex.
// Note: VITESS uses (X,Y,Z) with X as beam axis; Geant4 uses Z as beam axis
void PrimaryGenerator::GeneratePrimaryVertex(G4Event* event){

  if (!fInputFile.is_open()) {
    G4cout << "ERROR: No readable neutron data file." << G4endl;
    G4cout << "CONFIGURATION OPTIONS:" << G4endl;
    G4cout << "  1. Macro command: /powtex/source/inputFile <path>" << G4endl;
    G4cout << "  2. Command line:  --input-file <path>" << G4endl;
    G4RunManager::GetRunManager()->AbortRun(true);
    return;
  }

  // Sample position shift along beam axis (for aligning sample in apparatus)
  G4double sample_shift = 0*cm;   // Adjustable if sample repositioning needed

  // Malformed lines were reported when the file was counted; skip them silently here.
  std::string line;
  G4double data[9];
  while (std::getline(fInputFile, line)) {
    if (ParseInputLine(line, data) != InputLine::kNeutron) {
      continue;
    }
    ++fNeutronsRead;

    //====================================================================
    // VERTEX CREATION SECTION
    //====================================================================
    G4ParticleDefinition* particleDefinition = G4ParticleTable::GetParticleTable()->FindParticle("neutron");
    G4PrimaryParticle* particle = new G4PrimaryParticle(particleDefinition);

    // COORDINATE TRANSFORMATION:
    // VITESS uses X as beam axis: (X_vitess, Y_vitess, Z_vitess)
    // Geant4 uses Z as beam axis: (X_g4, Y_g4, Z_g4)
    // Mapping: X_g4 = Z_vitess, Y_g4 = Y_vitess, Z_g4 = X_vitess (+ shift)
    G4ThreeVector positionA(data[5]*cm,data[4]*cm,data[3]*cm + sample_shift);

    // Create primary vertex at specified position and time-of-flight
    G4PrimaryVertex* vertex = new G4PrimaryVertex(positionA,data[0]*millisecond);

    // KINETIC ENERGY & MOMENTUM CALCULATION
    // Get neutron rest mass
    G4double mc = particle->GetMass();

    // Calculate kinetic energy from wavelength using de Broglie relation:
    // E = h²/(2*m*λ²) ≈ 0.081805 eV·Å² / λ²
    // (constant 0.081805 is h²/(2*m_n) in these units)
    G4double kine = 0.081805*eV/data[1]/data[1];

    // Calculate total momentum: p = sqrt(E*(E + 2*m*c²))
    G4double tmom = std::sqrt(kine*(kine+2*mc));

    // Set momentum using unit direction vector scaled by total momentum
    // Note: direction components follow coordinate transformation (swap X,Z)
    particle->SetMomentum(data[8]*tmom,data[7]*tmom,data[6]*tmom);

    // Attach particle to vertex
    vertex->SetPrimary(particle);

    // Set statistical weight for this event
    vertex->SetWeight(data[2]);

    // Add vertex to current event and attach neutron number information
    event->AddPrimaryVertex(vertex);
    event->SetUserInformation(new NeutronEventInformation(fNeutronsRead));

    // Stop the run after the last neutron, unless this is the run's last event anyway.
    // A soft abort completes this event, so no event without a neutron follows.
    G4RunManager* runManager = G4RunManager::GetRunManager();
    if (fNeutronsRead == fNeutronsInFile &&
        event->GetEventID() + 1 < runManager->GetNumberOfEventsToBeProcessed()) {
      runManager->AbortRun(true);
    }
    return;
  }

  // Reached only when a run starts with the file already used up.
  G4cout << "WARNING: all " << fNeutronsInFile << " neutrons of " << fInputFilePath
         << " were already simulated; this event has no neutron."
         << "Set the input file again to start over." << G4endl;
  G4RunManager::GetRunManager()->AbortRun(true);
}
