//******************************************************************************
// PowtexConstruction.hh
//
// Geometry entry point for the Powtex detector.
//
// This class owns the Geant4 detector construction workflow:
// - define detector materials via PowtexMaterialsCatalog
// - build the world volume
// - delegate detailed Mantle geometry assembly to MantleDetectorBuilder
//
// The heavy geometry logic is modularized into dedicated builder classes
// (MantleDetectorBuilder, PowtexMaterialsCatalog) for better maintainability.
//
// 1.00 IS, ESS, 2022:  First version.
//******************************************************************************
//

#ifndef PowtexConstruction_h
#define PowtexConstruction_h 1

class G4VPhysicalVolume;
class G4Material;
class PowtexDetectorMessenger;

#include "DetectorConfig.hh"
#include "endcap/EndcapDetectorBuilder.hh"
#include "G4VUserDetectorConstruction.hh"

#include <memory>

/// Main detector construction class for Powtex
/// Builds the complete detector hierarchy, including Mantle modules,
/// material assignment, and world placement.
class PowtexConstruction : public G4VUserDetectorConstruction
{
  public:
  
    /// Constructor
    PowtexConstruction();
    /// Construct with explicit configuration
    explicit PowtexConstruction(const PowtexDetectorConfig& config);
    /// Destructor
    ~PowtexConstruction();
    
    /// Build and return the master world physical volume.
    /// This method is called by Geant4 at initialization time.
    G4VPhysicalVolume* Construct();

    int GetNoSegments() const;

    /// First ring module the Mantle builds (MantleConfig::module_first). The assembly
    /// imprint counter starts at 0 however narrow the window is, so EventAction adds
    /// this to recover the absolute module number.
    int GetMantleModuleFirst() const;

    /// First phi-ring slot the given endcap builds (SumoConfig::sector_first_frontal/_rear).
    /// G4AssemblyVolume's imprint counter is per-assembly and so restarts at 1 on each side;
    /// EventAction adds this to recover the absolute sector number.
    int GetEndcapSectorFirst(EndcapDetectorBuilder::Side side) const;

    /// Enable/disable the SUMO endcaps (used by PowtexDetectorMessenger).
    /// Schedules a geometry rebuild for the next /run/beamOn when the
    /// requested state differs from the current configuration.
    void SetEndcapsEnabled(G4bool frontal, G4bool rear);

  private:

    /// Detector configuration used to build all components.
    PowtexDetectorConfig config_;

    /// Reserved hook for optional world material override.
    /// Kept for backward compatibility with earlier geometry variants.
    G4Material* fMaterial;

    /// UI messenger for detector-level toggles (endcaps).
    std::unique_ptr<PowtexDetectorMessenger> messenger_;
};

#endif

