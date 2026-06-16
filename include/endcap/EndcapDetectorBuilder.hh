//******************************************************************************
// EndcapDetectorBuilder.hh
//
// Builds one SUMO endcap detector (frontal or rear) into the Geant4 world.
//
// One instance covers one endcap.  The two endcaps share the same cassette
// geometry; the rear endcap differs only by an additional Ry(180°) applied at
// imprint time (see geometry/sumo/extract/endcap_geometry.md §2).
//
// Construction follows the parametric, world-frame-reference-assembly approach:
//   - each SUMO module type (1..5) is built once as a cassette assembly
//     (gas voxels + central cathode + Al haube), in a cassette-local frame;
//   - the cassettes are tiled azimuthally into a module assembly using the
//     per-cassette (centroid, orientation) derived from SumoModuleConfig;
//   - the module assembly is imprinted n_sectors times with Rz(-phi_i) (+Ry(180°) for
//     the rear endcap), reproducing the n_sectors phi sectors.
//******************************************************************************
#ifndef EndcapDetectorBuilder_h
#define EndcapDetectorBuilder_h 1

#include "DetectorComponent.hh"
#include "DetectorConfig.hh"
#include "PowtexMaterialsCatalog.hh"

#include "G4Colour.hh"

/// Visualization colours used by the endcap builder.
struct EndcapVisualization
{
  G4Colour gas_side0;
  G4Colour gas_side1;
  G4Colour haube;
  G4Colour converter;
  G4Colour cathode;
};

/// Builds one SUMO endcap (frontal or rear).
class EndcapDetectorBuilder : public DetectorComponent
{
  public:
    enum class Side { kFrontal, kRear };

    EndcapDetectorBuilder(const SumoConfig& config,
                          const PowtexMaterialsCatalog& materials,
                          Side side,
                          const EndcapVisualization& vis);

    void Construct(G4LogicalVolume* world) override;

  private:
    SumoConfig config_;
    PowtexMaterialsCatalog materials_;
    Side side_;
    EndcapVisualization vis_;

    G4String tag_;     ///< "EF" (forward) or "ER" (rear)
    G4int det_id_;     ///< 8 (forward) or 9 (rear)
};

#endif
