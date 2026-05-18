//******************************************************************************
// DetectorComponent.hh
//
// Lightweight interface for detector subcomponents that can attach themselves
// to the Geant4 world logical volume.
//******************************************************************************
#ifndef DetectorComponent_h
#define DetectorComponent_h 1

class G4LogicalVolume;

/// Interface for detector subcomponents that build their geometry into the world.
class DetectorComponent
{
  public:
    virtual ~DetectorComponent() = default;

    /// Build and place geometry into the provided world logical volume.
    virtual void Construct(G4LogicalVolume* world) = 0;
};

#endif
