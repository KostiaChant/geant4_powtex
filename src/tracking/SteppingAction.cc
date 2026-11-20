// 1.00 IS, ESS


#include "tracking/SteppingAction.hh"
#include "tracking/EventAction.hh"
#include "G4Track.hh"
#include "globals.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4TrackStatus.hh"
#include "G4VPhysicalVolume.hh"
#include "G4ParticleDefinition.hh"
#include "G4ProcessManager.hh"

SteppingAction::SteppingAction(EventAction& eventAction)
  : fEventAction(eventAction)
{ }


SteppingAction::~SteppingAction()
{ }


void SteppingAction::UserSteppingAction(const G4Step* fStep) 
{ 
  G4Track* fTrack = fStep->GetTrack();

  const G4String& name = fTrack->GetDefinition()->GetParticleName(); 
  const G4String& str_vol = fStep->GetPreStepPoint()->GetPhysicalVolume()->GetName();

  // only interested in the charged particles that reach the gas layer (gas voxel) inside the detector 
  if ((name =="alpha" || name == "Li7") && str_vol.find("GasLayer") != G4String::npos){ 
    fEventAction.AddGasStep(fStep);
  }

//  trick to avoid the infinite looping 	 

    if (fTrack->GetCurrentStepNumber() > 500){
    
      fTrack->SetTrackStatus(fKillTrackAndSecondaries);
      // inform end of tracking to the physics processes 
      fTrack->GetDefinition()->GetProcessManager()->EndTracking();
      }
}
