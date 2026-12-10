//
// NeutronEventInformation - links a Geant4 event to the corresponding neutron in the input file
//
// Each event represents one simulated neutron. PrimaryGenerator attaches this object to the
// event, and EventAction writes the neutron's index (1-based) into the output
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
  // neutronIndex: 1-based, counting the valid data lines of the input file
  explicit NeutronEventInformation(G4long neutronIndex) : fNeutronIndex(neutronIndex) {}

  G4long GetNeutronIndex() const { return fNeutronIndex; }

  void Print() const override
  {
    G4cout << "Neutron index in the input file: " << fNeutronIndex << G4endl;
  }

private:
  G4long fNeutronIndex;
};

#endif
