//******************************************************************************
// MantleDetectorBuilder.hh
//
// Builds the Mantle detector geometry and lookup tables.
//******************************************************************************
#ifndef MantleDetectorBuilder_h
#define MantleDetectorBuilder_h 1

#include "DetectorComponent.hh"
#include "DetectorConfig.hh"
#include "PowtexMaterialsCatalog.hh"

#include "G4Colour.hh"

/// Visualization colors used by the Mantle builder.
struct MantleVisualization
{
  G4Colour gas_top_left;
  G4Colour gas_bottom_left;
  G4Colour gas_top_right;
  G4Colour gas_bottom_right;
  G4Colour haube;
  G4Colour converter;
  G4Colour shield;
};

/// Mantle detector construction extracted from the monolithic include.
class MantleDetectorBuilder : public DetectorComponent
{
  public:
    MantleDetectorBuilder(const MantleConfig& config,
                          const PowtexMaterialsCatalog& materials,
                          const MantleVisualization& vis);

    void Construct(G4LogicalVolume* world) override;

  private:
    MantleConfig config_;
    PowtexMaterialsCatalog materials_;
    MantleVisualization vis_;

    G4int module_first_;  ///< first ring module built, 0-based
    G4int module_count_;  ///< modules built; the 0 sentinel is resolved to no_modulesM here
};

#endif
