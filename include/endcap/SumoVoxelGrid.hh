//******************************************************************************
// SumoVoxelGrid.hh
//
// Builder for the gas voxels of one SUMO endcap module type, driven by the
// sensitive-volume ENVELOPE (8 world-frame corners; see
// geometry/sumo/extract/sumo_envelope.json and endcap_geometry.md).
//
// Every voxel is the exact TRILINEAR cell of the module's 8 corners:
//   voxel (strip S, wire a, plane e) spans nodes (S..S+1, a..a+1, e..e+1)
//   in parameter space (u=S/16, v=a/16, w=e/Nc), evaluated by LocalCorner().
// cassette k occupies planes {2k, 2k+1} straddling its central cathode.
//
// Because the module's front (V) and back (H) corner faces are parallel planes
// (verified to 0.000° for all 5 types), choosing the module-local z-axis along
// their common normal n makes every voxel's two strip-faces lie at constant,
// parallel local z — exactly G4GenericTrap's requirement — so the trilinear
// cell is reproduced EXACTLY (no shape approximation).
//
// CONSTANT-THICKNESS walls (Mantel generalization): every structural face
// (cathode, converter coats, haube walls) is an envelope face quad OFFSET to
// the parallel surface at normal distance t. Each corner moves along its OWN
// lattice line (∂P/∂w for node quads, ∂P/∂v for side quads — both ⊥ local z)
// by t · D/(n̂·D) — the /cosθ offset of MantelDetectorBuilder, per corner.
// Node quads are planar, so the offset corners land exactly on the parallel
// plane; staying on lattice lines means a face never strays out of its own
// (u,v) footprint (no tangential leakage into neighbours). Thicknesses and
// gas clearances are uniform; the GAS absorbs the plane fan (its w-faces hug
// the walls at a constant epsilon).
//
// Module-local axes (this class works in this frame; EndcapDetectorBuilder maps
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

#include <vector>

class G4LogicalVolume;
class G4Material;

/// Builds the trilinear gas voxels of one SUMO module type (all cassettes).
class SumoVoxelGrid
{
  public:
    /// @param module   envelope + counts + cassette_gap for this SUMO module type
    /// @param moduleN  human-readable module type 1..5 (used in volume names)
    /// @param tag      SteppingAction tag, "EF" (forward) or "ER" (rear)
    SumoVoxelGrid(const SumoModuleConfig& module, G4int moduleN, const G4String& tag,
                  G4double Althick, G4double Bthick, G4int nStrips, G4int nWires,
                  G4double gas_side_margin_inner, G4double gas_conv_gap,
                  G4double gas_wire_margin, G4double gas_strip_margin);

    /// Create the gas voxel logical volumes for all cassettes.
    void Build(G4Material* gas_mat, const G4Colour& side0_vis, const G4Colour& side1_vis);

    G4int NStrips() const { return n_strips_; }
    G4int NWires() const { return n_wires_; }
    G4int Cassettes() const { return module_.cassettes; }
    G4int NPlanes() const { return module_.n_planes; }

    /// Module-local -> world rotation (columns = local x,y,z in world).
    const G4RotationMatrix& ModuleRotation() const { return R_mod_; }
    /// Module origin (centroid of the 8 corners) in the world frame.
    const G4ThreeVector& ModuleOrigin() const { return origin_; }

    /// Gas logical volume of voxel (cassette k, strip S, wire a, plane-local side 0/1).
    G4LogicalVolume* Logical(G4int k, G4int S, G4int a, G4int side) const;

    /// True trilinear CELL centre of voxel (k,S,a,side) in the module-local frame
    /// (un-inset — this is the physics pixel position for the lookup table).
    G4ThreeVector Center(G4int k, G4int S, G4int a, G4int side) const;

    // ── Geometry primitives for the builder's cathode / haube construction ──────────

    /// A trilinear point at parameters (u,v,w) ∈ [0,1]³, in the module-local frame.
    G4ThreeVector LocalCorner(G4double u, G4double v, G4double w) const;

    /// Parameter delta corresponding to a physical distance along an axis
    /// (axis 0 = strip u, 1 = wire v, 2 = plane w). Used to convert wall/margin
    /// thicknesses (mm) into trilinear-parameter insets.
    G4double DParam(G4int axis, G4double dist) const;

    /// Offset of the lattice point (u,v) on w-node surface e to the parallel plane
    /// at SIGNED normal distance t (+ toward +w), moving along the point's own
    /// lattice w-line: t · D/(n̂_e·D) with D = ∂P/∂w(u,v). Zero local-z component.
    G4ThreeVector WNodeShift(G4int e, G4double t, G4double u, G4double v) const;

    /// Same for the wire-side envelope face v = side (0/1): offset of lattice point
    /// (u,w) OUTWARD by normal distance t along its lattice v-line, using the face
    /// normal of the w-band [w0,w1] (per-cassette accuracy on the twisted face).
    G4ThreeVector VSideShift(G4int side, G4double w0, G4double w1, G4double t,
                             G4double u, G4double w) const;

    /// Conservative w-parameter pull-back from node e that guarantees at least
    /// normal distance t inside the node's plane anywhere on the face (uses the
    /// minimum plane-normal chord over the face corners, + 5 µm safety). Used to
    /// trim rail ends so they never protrude past a translated cap plane; the
    /// residual is a same-material hairline seam, never an overlap.
    G4double WParamInset(G4int e, G4double t) const;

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

    /// Half-length of a gas voxel along the strip (local z) axis — the same for every
    /// voxel of the module (strip depth is v,w-independent), after the strip margin.
    G4double GasHalfZ() const { return gas_half_z_; }

  private:
    G4ThreeVector CornerMm(G4int c) const;  ///< world corner c (mm applied)

    /// Unit normal of the near-planar quad `q` (diagonal cross product), oriented
    /// along `toward`.
    G4ThreeVector FaceNormal(const G4ThreeVector (&q)[4],
                             const G4ThreeVector& toward) const;

    /// Core of MakeCell: 8 corners (rel. to `center`) ordered for G4GenericTrap.
    Cell CellAbout(const G4ThreeVector (&pn)[4], const G4ThreeVector (&pf)[4],
                   const G4ThreeVector& center) const;

    SumoModuleConfig module_;
    G4int moduleN_;
    G4String tag_;

    G4int n_strips_;
    G4int n_wires_;

    G4double t_gas_cathode_;   ///< gas face-to-cathode-node distance (Althick/2+Bthick+margin_inner)
    G4double t_gas_boundary_;  ///< gas face-to-boundary-node distance (gap/2+Althick+Bthick+conv_gap)
    G4double strip_margin_;    ///< symmetric strip (u) inset [mm]
    G4double wire_margin_;     ///< symmetric wire (v) inset [mm]

    // Module-local frame and per-module derived scalars (set in the constructor).
    G4RotationMatrix R_mod_;   ///< local -> world
    G4RotationMatrix R_inv_;   ///< world -> local (cached)
    G4ThreeVector    origin_;  ///< world centroid of the 8 corners
    G4double d_strip_ = 0.;    ///< strip span along n (plane separation) [mm]
    G4double d_wire_  = 0.;    ///< wire span |meanA-meanI| [mm]
    G4double d_plane_ = 0.;    ///< plane span |meanR-meanL| [mm]
    G4double gas_half_z_ = 0.; ///< voxel half-length along local z [mm]

    /// Per-w-node face unit normals (index 0..n_planes), oriented toward +w.
    std::vector<G4ThreeVector> w_node_n_;

    // [k][S][a][side] -> gas logical volume.
    std::vector<std::vector<std::vector<std::vector<G4LogicalVolume*>>>> logical_;
};

#endif
