//
// ********************************************************************
// 1.00 IS, ESS  
// *                                                                  *
// ********************************************************************
//
//

//
// ============================================================================
// PrimaryGenerator - Reads neutron primaries from VITESS-generated data file
// ============================================================================
// This class implements the primary particle generation by reading from an
// input file containing neutron event data (ToF, wavelength, position, direction).
// 
// INPUT FILE PIPELINE:
// - Input file path can be set in two ways:
//   1. Command line: --input-file <path> (locks the path)
//   2. Macro command: /powtex/source/inputFile <path> (only if not command line;
//      while the path is locked, the command rewinds to the first neutron)
// - The PrimaryGeneratorMessenger handles macro commands via UI
// - Setting the file opens it at the first neutron and counts its neutrons
// - Each event reads ONE neutron (one data line); a run continues where the
//   previous run stopped, and stops after the last neutron of the file
//
#ifndef PrimaryGenerator_h
#define PrimaryGenerator_h 1

#include "G4VPrimaryGenerator.hh"
#include "globals.hh"

#include <fstream>

class G4Event;
class PrimaryGeneratorMessenger;

class PrimaryGenerator : public G4VPrimaryGenerator
{
public:
  PrimaryGenerator();
  ~PrimaryGenerator();
  
public:
  // Main generation method called once per event: adds the next neutron of the file
  void GeneratePrimaryVertex(G4Event*) override;
  
  // Input file configuration methods
  // SetInputFilePath: called by messenger from macro commands (can be overridden)
  void SetInputFilePath(const G4String& filePath);
  // SetInputFilePathFromCommandLine: command line override (locks file path)
  void SetInputFilePathFromCommandLine(const G4String& filePath);
  const G4String& GetInputFilePath() const;

  // Neutrons handed out so far from the current file, and the file's total
  G4long GetNeutronsRead() const;
  G4long GetNeutronsInFile() const;

  // Sets the default of /run/beamOn to the number of neutrons not yet simulated,
  // so a bare /run/beamOn simulates the rest of the file
  void UpdateBeamOnDefault() const;
 
private:
  // Opens fInputFilePath at the first neutron, counts its neutrons and publishes
  // the count as the alias {nNeutrons}
  void OpenInputFile();
  
  // Input file path from VITESS neutron simulation
  G4String fInputFilePath;
  
  // Flag to lock input file when set from command line (prevents macro override)
  G4bool fInputFileLockedByCommandLine;

  // The open input file; reading continues from here in the next event
  std::ifstream fInputFile;
  G4long fNeutronsInFile;
  G4long fNeutronsRead;
  
  // UI messenger for handling /powtex/source/inputFile commands from macros
  PrimaryGeneratorMessenger* fMessenger;
  
};

 inline const G4String& PrimaryGenerator::GetInputFilePath() const { return fInputFilePath; }
 inline G4long PrimaryGenerator::GetNeutronsRead() const { return fNeutronsRead; }
 inline G4long PrimaryGenerator::GetNeutronsInFile() const { return fNeutronsInFile; }
#endif


