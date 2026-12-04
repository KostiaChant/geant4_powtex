//
// NeutronEventInformation - links a Geant4 event to the corresponding neutron in the input file
//
// Each event represents one simulated neutron. PrimaryGenerator attaches this object to the
// event, and EventAction writes the neutron's number (1-based) into the output
// (data/intermediate_files/myfile_info.txt), so a detection can be traced back to the
// corresponding neutron track in the VITESS input file. The Geant4 event ID cannot serve,
// because it restarts at 0 in every run while runs continue through the file.
#ifndef NeutronEventInformation_h
#define NeutronEventInformation_h 1

#include "G4VUserEventInformation.hh"
#include "G4ios.hh"
#include "globals.hh"

class NeutronEventInformation : public G4VUserEventInformation
{
public:
  // neutronNumber: 1-based, counting the valid data lines of the input file
  explicit NeutronEventInformation(G4long neutronNumber) : fNeutronNumber(neutronNumber) {}

  G4long GetNeutronNumber() const { return fNeutronNumber; }

  void Print() const override
  {
    G4cout << "Neutron number in the input file: " << fNeutronNumber << G4endl;
  }

private:
  G4long fNeutronNumber;
};

#endif
