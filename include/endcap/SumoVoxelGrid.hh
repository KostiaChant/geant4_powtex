//******************************************************************************
// SumoVoxelGrid.hh
//
// Builder for SUMO endcap gas voxels.
//
// Unlike the Mantel (JalousieVoxelGrid), the SUMO cassette seems 
// (from the xml voxel map) to be a LINEAR trapezoidal prism: 
// voxel pitches are constant per module type and the voxel
// sizes follow a linear gas-height model and a bilinear strip-arc model
// (see geometry/sumo/extract/cassette_geometry.md).  This class builds the 16x16x2
// gas voxels (strips x wires x sides) of a single cassette in a cassette-local,
// axis-aligned frame and exposes their centres and logical volumes so the
// EndcapDetectorBuilder can place them.
//
// Cassette-local axes:
//   x_c -> side direction  (e index, 2 cathode sides, blade normal)
//   y_c -> wire direction  (a index, radial-ish)
//   z_c -> strip direction (S index, beam-ish, the long axis)
//******************************************************************************
#ifndef SumoVoxelGrid_h
#define SumoVoxelGrid_h 1

#include "DetectorConfig.hh"

#include "G4Colour.hh"
#include "G4String.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"

#include <vector>

class G4LogicalVolume;
class G4Material;

/// Builds the gas voxels of one SUMO cassette type (shared across cassettes).
class SumoVoxelGrid
{
  public:
    /// @param module   primitive parameters for this SUMO module type
    /// @param moduleN  human-readable module type 1..5 (used only for naming)
    /// @param tag      SteppingAction tag, "EF" (forward) or "ER" (rear)
    /// @param Althick  aluminium cathode thickness (from SumoConfig)
    /// @param Bthick   boron converter thickness (from SumoConfig)
    /// @param nStrips  number of strip voxels (from SumoConfig::n_strips)
    /// @param nWires   number of wire voxels  (from SumoConfig::n_wires)
    SumoVoxelGrid(const SumoModuleConfig& module, G4int moduleN, const G4String& tag,
                  G4double Althick, G4double Bthick, G4int nStrips, G4int nWires,
                  G4double gas_side_margin_outer, G4double gas_side_margin_inner,
                  G4double gas_wire_margin);

    /// Create the gas voxel logical volumes.
    void Build(G4Material* gas_mat,
               const G4Colour& side0_vis,
               const G4Colour& side1_vis);

    G4int NStrips() const { return n_strips_; }
    G4int NWires() const { return n_wires_; }

    /// Cassette-local centre of voxel (S, a, side) in Geant4 length units.
    G4ThreeVector Center(G4double S, G4double a, G4int side) const;

    /// Logical volume of voxel (S, a, side) (shared across cassettes/sectors).
    G4LogicalVolume* Logical(G4int S, G4int a, G4int side) const;

    // Envelope half-extents derived from the voxel lattice (for the haube).

    /// Side-direction (x_c) |x| of the OUTER (neighbour-facing) gas face at strip face
    /// S_face and wire index a (bilinear in both, margin-included). Single source of
    /// truth for the gas outer face: the haube cavity corners are built directly from
    /// this so they cannot drift from the gas voxels. Linear extrapolation to a = -0.5
    /// and NWires()-0.5 gives the four envelope corners used to build the haube G4Trap.
    G4double GasOuterFaceX(G4double S_face, G4double a) const
    {
      return cathode_half_ + StripArc(S_face, a) - gas_side_margin_outer_;
    }

    /// Wire-direction (y_c) envelope half-extent at strip face S_face
    /// (e.g. -0.5 for the near face, NStrips()-0.5 for the far face).
    G4double EnvelopeHalfY(G4double S_face) const
    {
      return n_wires_ * GasHeight(S_face) / 2.0;
    }

    /// Strip-direction (z_c) envelope half-extent of the voxel lattice.
    G4double EnvelopeHalfZ() const { return n_strips_ * module_.strip_step / 2.0; }

  private:
    G4double GasHeight(G4double S) const;       ///< wire-direction voxel extent
    G4double StripArc(G4double S, G4double a) const; ///< side-direction voxel extent

    // Gas face-x single source of truth. GasOuterFaceX() (public, above) gives the outer
    // face; these give the flat inner face and the derived half-width / face centre, so
    // Build() (half-widths + side tilt) and Center() (centroid) cannot algebraically
    // drift from one another regardless of the StripArc(S,a) model.

    /// |x| of the INNER (cathode-facing) gas face — pinned flat, independent of S.
    G4double InnerFaceX() const { return cathode_half_ + gas_side_margin_inner_; }
    /// Gas voxel half-width (x_c) at strip face S_face, wire a.
    G4double HalfWidthAt(G4double S_face, G4double a) const
    { return (GasOuterFaceX(S_face, a) - InnerFaceX()) / 2.0; }
    /// |x| of the gas voxel face centre at strip face S_face, wire a.
    G4double FaceCentreX(G4double S_face, G4double a) const
    { return (GasOuterFaceX(S_face, a) + InnerFaceX()) / 2.0; }

    SumoModuleConfig module_;
    G4int moduleN_;
    G4String tag_;

    G4int n_strips_;
    G4int n_wires_;

    // Derived once in the constructor (valid before Build()).
    G4double cathode_half_          = 0.;  ///< half-thickness of the central cathode (x_c)
    G4double gas_side_margin_outer_ = 0.;  ///< x reduction on the outer (neighbour) face
    G4double gas_side_margin_inner_ = 0.;  ///< x reduction on the inner (cathode) face
    G4double gas_wire_margin_       = 0.;  ///< symmetric y half-height reduction per voxel

    // [S][a][side] -> logical volume.
    std::vector<std::vector<std::vector<G4LogicalVolume*>>> logical_;
};

#endif
