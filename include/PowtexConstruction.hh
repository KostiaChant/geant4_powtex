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

    /// Number of Mantle modules in the full ring (MantleConfig::no_modulesM).
    int GetMantleModulesCount() const;

    /// Number of phi sectors in the full ring of each endcap (SumoConfig::n_sectors).
    int GetEndcapSectorsCount() const;

    /// True if the next Construct() builds at least one part: the Mantle or an endcap.
    G4bool BuildsAnyPart() const;

    // Setters for PowtexDetectorMessenger. The geometry is built by /run/initialize, so
    // they take effect only when called before it (the commands are PreInit only).

    /// Enable/disable the Mantle.
    void SetMantleEnabled(G4bool enabled);

    /// Enable/disable the SUMO endcaps.
    void SetEndcapsEnabled(G4bool frontal, G4bool rear);

    /// Mantle modules to build: [first, first + count), count 0 = the whole ring.
    void SetMantleModuleWindow(G4int first, G4int count);

    /// Phi-ring slots the given endcap builds: [first, first + count), count 0 = all.
    void SetEndcapSectorWindow(EndcapDetectorBuilder::Side side, G4int first, G4int count);

  private:

    /// Detector configuration used to build all components.
    PowtexDetectorConfig config_;

    /// Reserved hook for optional world material override.
    /// Kept for backward compatibility with earlier geometry variants.
    G4Material* fMaterial;

    /// UI messenger for the /powtex/detector/ commands.
    std::unique_ptr<PowtexDetectorMessenger> messenger_;
};

#endif

