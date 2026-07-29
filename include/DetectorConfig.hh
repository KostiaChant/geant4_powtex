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
  /// gas). The default 0.3 mm is a SEED value (engineering clearance assumption).
  ///
  /// FREE to change, including down to a densely packed detector. MINIMUM 1 um — the same
  /// floor as the numerical clearances in SumoConfig, and for the same reason: at gap = 0
  /// the two neighbouring Al cap faces become one surface. Note that exactly 0 was ALSO
  /// measured clean (0 overlap reports, 0 navigator pushes), because both faces are the
  /// same node quad offset by +-gap/2 and so coincide analytically rather than by
  /// arithmetic accident — but 1 um is the value to rely on.
  ///
  /// Raising it costs gas: each cassette's two gas planes lose gap/2 of thickness along
  /// the plane normal, and SUMO1's thinnest plane (4.39 mm at 0.3 mm) reaches zero at
  /// 8.96 mm. Per-module ceilings: SUMO1 8.96, SUMO2 13.48, SUMO3 15.70, SUMO4 14.39,
  /// SUMO5 14.16 mm. VERIFY any change via geometry/sumo/verify/check_wall_closure.py
  /// (reports the thinnest gas plane) and macros/check_endcap_overlaps_census.mac.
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

  // ── Numerical clearances ───────────────────────────────────────────────────────────
  // The five below carry NO physics. They exist only so that no two volume faces
  // coincide: Geant4 treats surfaces closer than kCarTolerance as the SAME surface, which
  // makes the geometry ill-defined and navigation unreliable. This application runs at the
  // default kCarTolerance = 1 nm (neither SetSurfaceTolerance nor SetWorldMaximumExtent is
  // ever called), so 1 nm is the hard representational floor.
  //
  //        MINIMUM FOR ALL FIVE — AND FOR SumoModuleConfig::cassette_gap — IS 1 um.
  //
  // 1 um = 1000 x kCarTolerance, and is the smallest value that also reports clean.
  // Measured 2026-07-28/29 AT THIS SETTING, at cassette_gap = 0.3 mm, 1 um and 0 exactly:
  // 0 wall-involved overlap reports (census, 12121 volumes) and 0 navigator pushes over
  // ~70k detections. At 0.1 um the census reports 4-9 cap<->rail overlaps. A wider
  // bisection (10 um down to 1 nm, ~283k detections) showed tracking clean at EVERY value,
  // so the overlap check is the binding constraint here, not tracking -- but note it
  // samples where neutrons convert, so a null tracking result is weaker evidence than the
  // count suggests. Going below 1 um recovers only ~0.02 % of gas volume.
  //
  // None of the five depends on cassette_gap: every one is an exact parallel offset of
  // the same envelope quad the facing surface is built from, so closing the cassette gap
  // does not erode any of them. Re-verify any change with
  // geometry/sumo/verify/check_wall_closure.py + macros/check_endcap_overlaps_census.mac.

  /// Normal clearance between a gas plane's cathode-facing face and its central-cathode
  /// B4C converter surface. The two faces are exact translates of the same cathode-node
  /// quad (constant-thickness construction), so this is a pure numerical anti-overlap
  /// epsilon — it holds uniformly over the whole face, independent of the plane fan.
  /// MINIMUM 1 um (see above). Realised clearance = this value exactly.
  G4double gas_side_margin_inner = 1. * um;

  /// Normal clearance between a gas plane's haube-facing face and the haube cavity
  /// (= boron-lining inner surface): the haube-side twin of gas_side_margin_inner,
  /// likewise an exact-parallel numerical epsilon.
  /// MINIMUM 1 um (see above). Realised clearance = this value exactly.
  G4double gas_conv_gap = 1. * um;

  /// Wire-direction (y_c) half-height reduction applied symmetrically to each gas voxel.
  /// Adjacent wire rows share a face (no physical wall between them); this nudge turns the
  /// coincident contact into a gap, eliminating numerical wire-wire overlaps.
  /// MINIMUM 1 um (see above). NOTE the realised wire-to-wire gap VARIES: it is 2x this
  /// value scaled by the local/mean wire-chord ratio, which spans 0.834..1.179 across a
  /// module (SumoVoxelGrid::DParam divides by the MEAN chord d_wire), i.e. 1.67..2.36 um
  /// at the default. Always above the floor, so never the binding clearance.
  G4double gas_wire_margin = 1. * um;

  /// Strip-direction (z_c) half-length reduction applied symmetrically to each gas voxel.
  /// Strip sibling of gas_wire_margin: adjacent strips share a face with no physical wall,
  /// so this anti-overlap epsilon separates them.
  /// MINIMUM 1 um (see above). Realised strip-to-strip gap is exactly 2x this value
  /// everywhere — unlike the wire case, local z is linear in u, so there is no spread.
  G4double gas_strip_margin = 1. * um;

  /// Clearance where a haube side wall (_vlo/_vhi) or strip-end rail (_ulo/_uhi) butts
  /// against the inner surface of a w-cap. Both faces are exact parallel offsets of the
  /// same inter-cassette node quad, so this holds uniformly at every corner of every
  /// cassette — it is what stops the butt joint from becoming a coincident surface.
  /// MINIMUM 1 um (see above). Realised clearance = this value exactly. This is the
  /// clearance the census is most sensitive to: it is the cap<->rail joint that reports
  /// overlaps once the value drops to 0.1 um.
  G4double wall_seam = 1. * um;

  // Phi tiling about the world −z axis (geometry/sumo/extract/endcap_geometry.md §3–4).
  // 24 copies × 12° = 288° centre-to-centre span (276° first-to-last); 84° gap
  // on the far side of the instrument housing (no cassettes there by design).
  G4int    n_sectors     = 2; // sectors built; 1 for intra-cassette checks, 24 for production
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  // Per-module-type envelopes: indices 0..4 → SUMO1..5. The 8 corners and the cassette /
  // plane counts come from SumoEnvelopeData (generated).
  SumoModuleConfig modules[5] = {
    // N, cassettes,               n_planes,                corners,                     cassette_gap
    {1, SumoEnvelopeData::kSumoCassettes[0], SumoEnvelopeData::kSumoNPlanes[0], SumoEnvelopeData::kSumoCorners[0], 1.*um},
    {2, SumoEnvelopeData::kSumoCassettes[1], SumoEnvelopeData::kSumoNPlanes[1], SumoEnvelopeData::kSumoCorners[1], 1.*um},
    {3, SumoEnvelopeData::kSumoCassettes[2], SumoEnvelopeData::kSumoNPlanes[2], SumoEnvelopeData::kSumoCorners[2], 1.*um},
    {4, SumoEnvelopeData::kSumoCassettes[3], SumoEnvelopeData::kSumoNPlanes[3], SumoEnvelopeData::kSumoCorners[3], 1.*um},
    {5, SumoEnvelopeData::kSumoCassettes[4], SumoEnvelopeData::kSumoNPlanes[4], SumoEnvelopeData::kSumoCorners[4], 1.*um},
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
