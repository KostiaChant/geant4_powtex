//******************************************************************************
// DetectorConfig.hh
//
// Configuration structures for Powtex detector geometry.
//******************************************************************************
#ifndef DetectorConfig_h
#define DetectorConfig_h 1

#include "globals.hh"
#include "G4SystemOfUnits.hh"

#include "endcap/SumoEnvelopeData.hh"  // generated: kSumoCorners / kSumoCassettes / kSumoNPlanes

/// Detector-type ids written to myfile_info.txt / the lookup tables, the
/// volume-name tags parsed by SteppingAction, and the lookup-table file names
/// shared by the builders and the clearing code (Powtex.cc, PowtexConstruction).
/// All sides must agree on these; keep them defined only here.
namespace PowtexDetectorIds
{
  constexpr G4int kMantel        = 7;
  constexpr G4int kEndcapFrontal = 8;
  constexpr G4int kEndcapRear    = 9;

  constexpr const char* kEndcapFrontalTag = "EF";
  constexpr const char* kEndcapRearTag    = "ER";

  constexpr const char* kMantelLookupTableFile = "LookupTablePowtex.txt";
  constexpr const char* kSumoLookupTableFile   = "SumoLookupTablePowtex.txt";
}

/// Configuration for the Mantel detector geometry.
struct MantelConfig
{
  // Material thicknesses.
  G4double Bthick = 1.1 * um;     // boron converter thickness at normal incidence
  G4double Althick = 300. * um;   // aluminum cathode thickness

  // Shield and orientation.
  G4double shieldz = 5. / 2 * cm; // boron shielding half-length at detector back
  G4double tilt_theta = -10.;    // inclination angle in degrees

  // Segment/module layout.
  G4int nM = 8;                  // segments (cassettes) per module
  // From the IDF, number of modules is 29,
  // if you see less or more here, it is for visualisation/debugging purposes
  G4int no_modulesM = 1;        // modules around the beam axis in mantel
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
  // From the IDF, the initial placement angle should be -36 degrees
  // if you see a different value here, it is for visualisation/debugging purposes
  G4double init_angleM = -36.;    // module ring start angle (degrees)
  G4double dthetaM = 0.469 * deg; // angular pitch between neighboring strips

  // Clearances.
  G4double margin = 10. * mm;    // internal clearance in segment side directions
  G4double marginz = 3. * mm;    // internal clearance in segment longitudinal direction
  G4double margintb = 1.5 * mm;  // reserved top/bottom clearance for studies
  G4double seg_dist = 2. * mm;   // minimum spacing between adjacent segments
};

/// Geometry for one SUMO module type (SUMO1..5), driven by the sensitive-volume envelope.
///
/// The module's whole gas voxel map is the exact trilinear subdivision of 8 world-frame
/// corners (geometry/sumo/extract/sumo_envelope.json, generated into
/// include/endcap/SumoEnvelopeData.hh). SumoVoxelGrid builds each cassette's gas voxels as
/// trilinear cells of those corners; EndcapDetectorBuilder grows the Al cathode / B4C /
/// haube outward via the same carve-out chain as MantelDetectorBuilder. This supersedes the
/// old analytic shape fit (gas_height / strip_arc) and the per-cassette Kabsch placement
/// table — see geometry/sumo/extract/endcap_geometry.md.
struct SumoModuleConfig
{
  /// Annotation only — equals array index + 1 in SumoConfig::modules[].
  /// Do not use for index arithmetic; use the array index directly.
  G4int    N;
  /// Number of cassettes per module type: sequence {2,3,4,6,8} for SUMO1..5.
  /// Consumed by EndcapDetectorBuilder as the cassette loop bound.
  G4int    cassettes;
  /// Anode planes per module type (= 2 * cassettes). cassette k occupies planes {2k, 2k+1}.
  G4int    n_planes;

  /// The 8 sensitive-volume corners in the world frame (beam=z, up=y), phi=0 forward
  /// reference sector, units mm. Points into SumoEnvelopeData::kSumoCorners[N-1]; corner
  /// order VIL,VIR,VAL,VAR,HIL,HIR,HAL,HAR, i.e. index = i*4 + j*2 + k for
  /// (i,j,k) = (strip V/H, wire I/A, plane L/R) in {0,1}. SINGLE SOURCE of the geometry.
  const G4double (*corners)[3];

  /// CONSTANT PHYSICAL air gap between adjacent cassettes' haube walls within this module
  /// [length]. The seg_dist analogue for the endcap: each cassette's Al outer surface is
  /// the shared inter-cassette node quad translated inward by cassette_gap/2 along the
  /// face normal, so the gap is uniform over the whole face (the fan is absorbed by the
  /// gas). SEED value (engineering clearance assumption) — VERIFY via
  /// macros/check_endcap_overlaps_census.mac (n_sectors 1,3).
  G4double cassette_gap;
};

/// SUMO endcap configuration: shared parameters and per-type envelope array.
///
/// The per-module 8-corner envelopes come from include/endcap/SumoEnvelopeData.hh
/// (generated from geometry/sumo/extract/sumo_envelope.json). See endcap_geometry.md.
/// Volume-name tags for SteppingAction: "_EF_" for forward endcap, "_ER_" for rear.
struct SumoConfig
{
  // Material thicknesses (same as Mantel).
  G4double Bthick  = 1.1 * um;      ///< boron converter thickness
  G4double Althick = 300. * um;     ///< aluminium cathode thickness

  // Voxel counts per cassette side.
  G4int n_strips = 16;
  G4int n_wires  = 16;

  // ── Gas-voxel clearance margins ────────────────────────────────────────────────────
  // Each names the clearance on one face family. The inter-cassette air gap is per-module
  // (SumoModuleConfig::cassette_gap); the four below are shared. See endcap_geometry.md.

  /// Normal clearance between a gas plane's cathode-facing face and its central-cathode
  /// B4C converter surface. The two faces are exact translates of the same cathode-node
  /// quad (constant-thickness construction), so this is a pure numerical anti-overlap
  /// epsilon — it holds uniformly over the whole face, independent of the plane fan.
  G4double gas_side_margin_inner = 0.01 * mm;

  /// Normal clearance between a gas plane's haube-facing face and the haube cavity
  /// (= boron-lining inner surface): the haube-side twin of gas_side_margin_inner,
  /// likewise an exact-parallel numerical epsilon.
  G4double gas_conv_gap = 0.01 * mm;

  /// Wire-direction (y_c) half-height reduction applied symmetrically to each gas voxel.
  /// Adjacent wire rows share a face (no physical wall between them); this sub-µm nudge
  /// turns the coincident contact into a gap, eliminating numerical wire-wire overlaps.
  G4double gas_wire_margin = 0.005 * mm;

  /// Strip-direction (z_c) half-length reduction applied symmetrically to each gas voxel.
  /// Strip sibling of gas_wire_margin: adjacent strips share a face with no physical wall,
  /// so this anti-overlap epsilon separates them (was a hardcoded 0.1 mm literal).
  G4double gas_strip_margin = 0.05 * mm;

  // Phi tiling about the world −z axis (geometry/sumo/extract/endcap_geometry.md §3–4).
  // 24 copies × 12° = 288° centre-to-centre span (276° first-to-last); 84° gap
  // on the far side of the instrument housing (no cassettes there by design).
  G4int    n_sectors     = 1; // sectors built; 1 for intra-cassette checks, 24 for production
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  // Per-module-type envelopes: indices 0..4 → SUMO1..5. The 8 corners and the cassette /
  // plane counts come from SumoEnvelopeData (generated).
  SumoModuleConfig modules[5] = {
    // N, cassettes,               n_planes,                corners,                     cassette_gap
    {1, SumoEnvelopeData::kSumoCassettes[0], SumoEnvelopeData::kSumoNPlanes[0], SumoEnvelopeData::kSumoCorners[0], 0.3*mm},
    {2, SumoEnvelopeData::kSumoCassettes[1], SumoEnvelopeData::kSumoNPlanes[1], SumoEnvelopeData::kSumoCorners[1], 0.3*mm},
    {3, SumoEnvelopeData::kSumoCassettes[2], SumoEnvelopeData::kSumoNPlanes[2], SumoEnvelopeData::kSumoCorners[2], 0.3*mm},
    {4, SumoEnvelopeData::kSumoCassettes[3], SumoEnvelopeData::kSumoNPlanes[3], SumoEnvelopeData::kSumoCorners[3], 0.3*mm},
    {5, SumoEnvelopeData::kSumoCassettes[4], SumoEnvelopeData::kSumoNPlanes[4], SumoEnvelopeData::kSumoCorners[4], 0.3*mm},
  };
  
};

/// Top-level configuration for the Powtex detector.
struct PowtexDetectorConfig
{
  MantelConfig mantel;
  SumoConfig   sumo;

  G4bool enable_mantel = false;
  G4bool enable_frontal_endcap = true;
  G4bool enable_rear_endcap = false;
};

#endif
