//******************************************************************************
// SumoVoxelGrid.hh
//
// Builder for the gas voxels of one SUMO module type, driven by the
// sensitive-volume ENVELOPE (8 world-frame corners from SumoWorldCorners.hh; see
// docs/endcap_geometry.md).
//
// Every voxel is the exact TRILINEAR cell of the SUMO module's 8 corners:
//   voxel (strip S, wire W, plane P) spans nodes (S..S+1, W..W+1, P..P+1)
//   in parameter space (s=S/n_strips, w=W/n_wires, p=P/n_planes); the trilinear
//   point r(s,w,p) is evaluated by LocalCorner().
// cassette K occupies planes {2K, 2K+1} straddling its central cathode.
//
// Because the SUMO module's front (V) and back (H) corner faces are parallel planes,
// choosing the local z-axis of the SUMO module along
// their common normal n makes every voxel's two strip-faces lie at constant,
// parallel local z — exactly G4GenericTrap's requirement — so the trilinear
// cell is reproduced exactly (no shape approximation).
//
// CONSTANT-THICKNESS walls (Mantle generalization): every structural face
// (cathode, converter coats, haube walls) is an envelope face quad OFFSET by a
// distance t. Each corner moves along its OWN lattice line (∂r/∂p for node quads,
// ∂r/∂w for side quads — both ⊥ to local z) by t · D/(n̂·D) — the /cosθ offset
// of MantleDetectorBuilder, per corner. For a slab between offsets t1 and t2, the
// distance from each point of one face to the other face, along the local normal
// at that point, is |t2 − t1| to within 1e-5 relative (docs/thickness_proof.md
// §5). Staying on lattice lines means a face never strays out of its own (s,w)
// footprint (no tangential leakage into neighbours). Thicknesses and gas
// clearances are uniform; the GAS absorbs the plane fan (its p-faces hug the
// walls at a constant epsilon).
//
// Local axes of the SUMO module (this class works in this frame; EndcapDetectorBuilder maps
// it to the world per phi-sector / endcap):
//   z_c  strip normal n (long axis, the parallel-plane normal)
//   y_c  wire direction (I->A), made ⟂ z
//   x_c  = y_c × z_c   (plane/side-ish)
//******************************************************************************
#ifndef SumoVoxelGrid_h
#define SumoVoxelGrid_h 1

#include "DetectorConfig.hh"

#include "G4Colour.hh"
#include "G4RotationMatrix.hh"
#include "G4String.hh"
#include "G4ThreeVector.hh"
#include "G4TwoVector.hh"
#include "globals.hh"

#include <array>
#include <vector>

class G4LogicalVolume;
class G4Material;

/// Builds the trilinear gas voxels of one SUMO module type (all cassettes).
class SumoVoxelGrid
{
  public:
    /// @param typeConfig  configuration for this SUMO module type, specifying
    ///                    the number of cassettes and anode planes.
    /// @param corners     the SUMO module's 8 world corners (SumoWorldCorners), units applied
    /// @param sumoT       human-readable SUMO module type 1..5 (used in volume names)
    /// @param tag         EventAction tag, "EF" (frontal) or "ER" (rear)
    /// @param cassette_gap  air gap between neighbouring cassettes' Haube walls
    SumoVoxelGrid(const SumoTypeConfig& typeConfig,
                  const std::array<G4ThreeVector, 8>& corners, G4int sumoT,
                  const G4String& tag,
                  G4double Althick, G4double Bthick, G4int nStrips, G4int nWires,
                  G4double cassette_gap, G4double gas_side_margin_inner, G4double gas_conv_gap,
                  G4double gas_wire_margin, G4double gas_strip_margin);

    /// Create the gas voxel logical volumes for all cassettes.
    void Build(G4Material* gas_mat, const G4Colour& side0_vis, const G4Colour& side1_vis);

    G4int NStrips() const { return n_strips_; }
    G4int NWires() const { return n_wires_; }

    /// Rotation from the SUMO module's local frame to the world (columns = local x,y,z in world).
    const G4RotationMatrix& SumoTypeRotation() const { return R_sumo_type_; }
    /// SUMO module origin (centroid of the 8 corners) in the world frame.
    const G4ThreeVector& SumoTypeOrigin() const { return origin_; }

    /// Gas logical volume of voxel (cassette K, strip S, wire W, plane-local side 0/1).
    G4LogicalVolume* Logical(G4int K, G4int S, G4int W, G4int side) const;

    /// True trilinear CELL centre of voxel (K,S,W,side) in the SUMO module's local frame
    /// (un-inset — this is the physics pixel position for the lookup table).
    G4ThreeVector Center(G4int K, G4int S, G4int W, G4int side) const;

    // ── Geometry primitives for the builder's cathode / haube construction ──────────

    /// The trilinear point r(s,w,p), (s,w,p) ∈ [0,1]³, in the SUMO module's local frame.
    G4ThreeVector LocalCorner(G4double s, G4double w, G4double p) const;

    /// Parameter delta corresponding to a physical distance along an axis
    /// (axis 0 = strip s, 1 = wire w, 2 = plane p). Used to convert wall/margin
    /// thicknesses (mm) into trilinear-parameter insets.
    G4double DParam(G4int axis, G4double dist) const;

    /// Offset of the lattice point (s,w) on p-node surface P to the parallel plane
    /// at SIGNED normal distance t (+ toward +p), moving along the point's own
    /// lattice p-line: t · D/(n̂_P·D) with D = ∂r/∂p(s,w). Zero local-z component.
    G4ThreeVector PlaneNodeShift(G4int P, G4double t, G4double s, G4double w) const;

    /// Same for the wire-side envelope face w = side (0/1): offset of lattice point
    /// (s,p) OUTWARD by normal distance t along its lattice w-line, using the face
    /// normal of the p-band [p0,p1] (one cassette's part of the side face).
    G4ThreeVector WireSideShift(G4int side, G4double p0, G4double p1, G4double t,
                                G4double s, G4double p) const;

    /// A generic-trap cell turned into G4GenericTrap input.
    struct Cell {
      std::vector<G4TwoVector> xy;  ///< 8 corners rel. to `center`, first 4 at -halfz, CW
      G4double halfz = 0.;          ///< half-length along local z (strip normal)
      G4ThreeVector center;         ///< local-frame placement point
    };

    /// G4GenericTrap-ready cell from its 8 explicit local-frame corners: pn = the 4
    /// corners of the near (-z) strip face, pf = the far face, in matching cyclic
    /// order (CW is normalized internally). All pn must share one local z, all pf
    /// another. Placed at its own centroid. Shared by gas voxels and wall slabs.
    Cell MakeCell(const G4ThreeVector (&pn)[4], const G4ThreeVector (&pf)[4]) const;

  private:
    /// Returns the world position of the c-th corner.
    G4ThreeVector WorldCorner(G4int c) const { return corners_[c]; }

    /// Unit normal of the near-planar quad `q` (diagonal cross product), oriented
    /// along `toward`.
    G4ThreeVector FaceNormal(const G4ThreeVector (&q)[4],
                             const G4ThreeVector& toward) const;

    /// Core of MakeCell: 8 corners (rel. to `center`) ordered for G4GenericTrap.
    Cell CellAbout(const G4ThreeVector (&pn)[4], const G4ThreeVector (&pf)[4],
                   const G4ThreeVector& center) const;

    SumoTypeConfig type_config_;
    std::array<G4ThreeVector, 8> corners_;
    G4int sumoT_;
    G4String tag_;

    G4int n_strips_;
    G4int n_wires_;

    G4double t_gas_cathode_;   ///< gas face-to-cathode-node distance (Althick/2+Bthick+margin_inner)
    G4double t_gas_boundary_;  ///< gas face-to-boundary-node distance (gap/2+Althick+Bthick+conv_gap)
    G4double strip_margin_;    ///< symmetric strip (s) inset [mm]
    G4double wire_margin_;     ///< symmetric wire (w) inset [mm]

    // The SUMO module's local frame and per-type derived scalars (set in the constructor).
    G4RotationMatrix R_sumo_type_;  ///< local -> world
    G4RotationMatrix R_inv_;   ///< world -> local (cached)
    G4ThreeVector    origin_;  ///< world centroid of the 8 corners
    G4double d_strip_ = 0.;    ///< strip span along n (plane separation) [mm]
    G4double d_wire_  = 0.;    ///< wire span |meanA-meanI| [mm]
    G4double d_plane_ = 0.;    ///< plane span |meanR-meanL| [mm]

    /// Per-p-node face unit normals (index P = 0..n_planes), oriented toward +p.
    std::vector<G4ThreeVector> plane_node_normal_;

    // [K][S][W][side] -> gas logical volume.
    std::vector<std::vector<std::vector<std::vector<G4LogicalVolume*>>>> logical_;
};

#endif
