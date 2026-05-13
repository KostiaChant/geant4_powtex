//******************************************************************************
// MantelDetectorBuilder.hh
//
// Builds the Mantel detector geometry and lookup tables.
//******************************************************************************
#ifndef MantelDetectorBuilder_h
#define MantelDetectorBuilder_h 1

#include "DetectorComponent.hh"
#include "DetectorConfig.hh"
#include "PowtexMaterialsCatalog.hh"

#include "G4Colour.hh"

/// Visualization colors used by the Mantel builder.
struct MantelVisualization
{
  G4Colour gas_top_left;
  G4Colour gas_bottom_left;
  G4Colour gas_top_right;
  G4Colour gas_bottom_right;
  G4Colour haube;
  G4Colour converter;
  G4Colour shield;
};

/// Mantel detector construction extracted from the legacy monolithic include.
class MantelDetectorBuilder : public DetectorComponent
{
  public:
    MantelDetectorBuilder(const MantelConfig& config,
                          const PowtexMaterialsCatalog& materials,
                          const MantelVisualization& vis);

    void Construct(G4LogicalVolume* world) override;

  private:
    const MantelConfig& config_;
    const PowtexMaterialsCatalog& materials_;
    MantelVisualization vis_;
};

#endif
