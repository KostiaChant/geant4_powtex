//
// ********************************************************************
// 1.00 IS, FRM2  
// *                                                                  *
// ********************************************************************
//
// SteppingAction - selects the steps that count towards a detection
//
// Geant4 calls it after every step of every track. It passes each step of an alpha or
// a 7Li inside a gas voxel to EventAction, which sums the energy deposit per voxel and
// writes the detection at the end of the event. It also kills tracks longer than 500
// steps to prevent infinite loops.
//
#ifndef SteppingAction_h
#define SteppingAction_h 1

#include "G4UserSteppingAction.hh"

class EventAction;

// Per-step hook that passes the gas steps of the reaction products to EventAction.
class SteppingAction : public G4UserSteppingAction
{
  public:
    explicit SteppingAction(EventAction& eventAction);
    virtual ~SteppingAction();
    
    // Called by Geant4 for every tracking step.
    // Every step of an alpha or 7Li inside a gas voxel goes to EventAction, which
    // sums the energy deposit per voxel.
    void UserSteppingAction(const G4Step*);
  private:
    EventAction& fEventAction;
};

#endif
