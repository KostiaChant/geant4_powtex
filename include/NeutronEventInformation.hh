//
// NeutronEventInformation - links a Geant4 event to its neutron in the input file
//
// Each event simulates one neutron. PrimaryGenerator attaches this object to the event; 
// EventAction writes the number into the output so a detection can be traced back
// to its line in the VITESS input file. The Geant4 event ID cannot serve, because
// it restarts at 0 in every run while runs continue through the file.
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
