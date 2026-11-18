//
// ********************************************************************
// 1.00 IS, FRM2  
// *                                                                  *
// ********************************************************************
//
//
#ifndef SteppingAction_h
#define SteppingAction_h 1

#include "G4UserSteppingAction.hh"
#include "PowtexConstruction.hh"

// Per-step hook used to capture detector-hit information at geometry boundaries.
class SteppingAction : public G4UserSteppingAction
{
  public:
    SteppingAction(const PowtexConstruction& construction);
    virtual ~SteppingAction();
    
    // Called by Geant4 for every tracking step.
    // The implementation filters relevant charged reaction products,
    // extracts detector indexing information, and appends one output row.
    void UserSteppingAction(const G4Step*);
  private:
    // Number of segments per module in Mantel
    int fno_segments;
    // First ring module the Mantel builds (MantelConfig::module_first). The imprint
    // counter is local to the build, running from 1 however narrow the window is, so the
    // absolute module number is the decoded index plus this.
    int fmodule_first;
    // First ring slot each endcap builds (SumoConfig::sector_first_frontal / _rear).
    // G4AssemblyVolume's imprint counter is per-assembly and therefore local to one side,
    // running 1..sector_count_, so the absolute sector number is imprint + first.
    int fsector_first_frontal;
    int fsector_first_rear;
};

#endif
