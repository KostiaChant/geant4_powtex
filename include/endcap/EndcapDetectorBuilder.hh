//******************************************************************************
// EndcapDetectorBuilder.hh
//
// Builds one SUMO endcap detector (frontal or rear) into the Geant4 world.
//
// One instance covers one endcap.  The two endcaps share the same cassette
// geometry; the rear endcap differs only by an additional Ry(180°) applied at
// imprint time (see docs/endcap_geometry.md, "Frame and world placement").
//
// Construction follows the parametric, world-frame-reference-assembly approach:
//   - each SUMO module (types 1..5) is built as an assembly of cassettes,
//     each cassette is built as an assembly of gas voxels, and each voxel is built
//     as a trilinear cell of the SUMO module's 8 world-frame corners (see SumoVoxelGrid).
//   - the SUMO module assembly is imprinted once per phi sector in this endcap's window, with
//     Rz(-phi_i) (+Ry(180°) for the rear endcap).  The window is the contiguous run of ring
//     slots [sector_first_, sector_first_ + sector_count_) and is chosen per side in
//     SumoConfig, so the two endcaps need not cover the same arc.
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

    G4int sector_first_;  ///< first ring slot this endcap builds, 0-based
    G4int sector_count_;  ///< slots built; the 0 sentinel is resolved to n_sectors here
};

#endif
