//******************************************************************************
// DetectorConfig.hh
//
// Configuration structures for Powtex detector geometry.
//******************************************************************************
#ifndef DetectorConfig_h
#define DetectorConfig_h 1

#include <string>

#include "globals.hh"
#include "G4SystemOfUnits.hh"

#include "endcap/SumoEnvelopeData.hh"  // generated: kSumoCorners / kSumoCassettes / kSumoNPlanes

/// Detector-type ids written to myfile_info.txt / the lookup tables, the
/// volume-name tags parsed by SteppingAction, and the output file paths
/// shared by the writers and the clearing code (Powtex.cc, PowtexConstruction).
/// All sides must agree on these; keep them defined only here.
namespace PowtexDetectorIds
{
  constexpr G4int kMantel        = 7;
  constexpr G4int kEndcapFrontal = 8;
  constexpr G4int kEndcapRear    = 9;

  constexpr const char* kEndcapFrontalTag = "EF";
  constexpr const char* kEndcapRearTag    = "ER";

  inline const std::string kIntermediateDir       = "data/intermediate_files";
  inline const std::string kHitsFile              = kIntermediateDir + "/myfile_info.txt";
  inline const std::string kMantelLookupTableFile = kIntermediateDir + "/LookupTablePowtex.txt";
  inline const std::string kSumoLookupTableFile   = kIntermediateDir + "/SumoLookupTablePowtex.txt";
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
  G4int no_modulesM = 1;        // FULL ring: modules around the beam axis in mantel
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  /// Which contiguous slice of the module ring is actually built — the Mantel twin of
  /// SumoConfig's per-endcap sector window. Module m (1-based) sits at
  /// init_angleM + (m-1)*nM*st_angle, so a window opens the barrel over a chosen arc.
  /// The intended use is figures: with fewer modules the opening follows whole module
  /// boundaries, which a renderer cutaway plane slicing through solids cannot do.
  ///
  /// This is a BUILD SELECTION, not a change of geometry: every module built sits exactly
  /// where it would in a full ring, and st_angle depends only on seg_dist and the segment
  /// width, so the pitch and every clearance are untouched.
  ///
  /// module_count == 0 means "all no_modulesM" — the default. To build NO modules, use
  /// enable_mantel; 0 is the "all" sentinel, not "none".
  ///
  /// Recorded module numbers are ABSOLUTE: first=14, count=15 writes modules 15..29 into
  /// LookupTablePowtex.txt and myfile_info.txt — the same numbers those angles carry in a
  /// full build, so tables from different builds line up row for row.
  ///
  /// MantelDetectorBuilder rejects first < 0, count < 0, or first + count > no_modulesM.
  G4int module_first = 0;
  G4int module_count = 0;

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
  // Module ring start angle (degrees); modules step +nM*st_angle from here.
  // Chosen so the ring's opening is centred on 270 deg, i.e. straight down, where the
  // endcap's own 46.6 deg opening sits (measured from its placement transforms). The
  // 232 segment centres span 231*1.24920 = 288.565 deg, leaving a 71.435 deg
  // complement: -54.2827 + 288.565 = 234.282, and 234.282 + 71.435/2 = 270.
  // Recompute this whenever seg_dist changes, since the span depends on the pitch.
  //
  // The IDF's -36 was used here previously, but POWTEXsurface.xml sweeps its 232
  // copies about the x axis in a frame whose relation to this one is unestablished,
  // so its start angle cannot be carried over directly.
  G4double init_angleM = -54.2827;
  G4double dthetaM = 0.469 * deg; // angular pitch between neighboring strips

  // Clearances.
  G4double margin = 10. * mm;    // internal clearance in segment side directions
  G4double marginz = 3. * mm;    // internal clearance in segment longitudinal direction
  G4double margintb = 1.5 * mm;  // reserved top/bottom clearance for studies
  // Air gap between adjacent segments' haube walls, at the outer face where they are
  // closest — a segment is a wedge, 15.2 mm thick inside and 22.8 mm outside, so that
  // is the radius that binds. MantelDetectorBuilder turns it into the pitch via
  // asin((2*Alx2 + seg_dist) / (dist_det + 2*Alz)).
  //
  // 0.2 mm reproduces the pitch this detector has always had (1.24920 deg vs 1.24915)
  // while making the clearance explicit. It replaces a 2 mm value that was measured at
  // seg_middle against an overstated segment width; those two errors cancelled, so the
  // resulting pitch was right but for reasons the formula did not state.
  //
  // Do not lower this towards the endcap's 0.3 mm cassette_gap seed by analogy: they
  // are gaps between different things. Verify any change with
  // macros/check_mantel_overlaps.mac (reduce n_stripsM to ~4 first — the check is
  // O(n^2) in sibling count and distY_seg does not depend on the strip count).
  G4double seg_dist = 0.2 * mm;
};

/// Geometry for one SUMO module type (SUMO1..5), driven by the sensitive-volume envelope.
///
/// The module's whole gas voxel map is the exact trilinear subdivision of 8 world-frame
/// corners (include/endcap/SumoEnvelopeData.hh, generated from the CDT workbook by
/// python_helper_scripts/ods_to_envelope_header.py). SumoVoxelGrid builds each cassette's gas voxels as
/// trilinear cells of those corners; EndcapDetectorBuilder grows the Al cathode / B4C /
/// haube outward via the same carve-out chain as MantelDetectorBuilder. This supersedes the
/// old analytic shape fit (gas_height / strip_arc) and the per-cassette Kabsch placement
/// table — see docs/endcap_geometry.md.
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
  /// SUMO5 14.16 mm. VERIFY any change via python_helper_scripts/check_wall_closure.py
  /// (reports the thinnest gas plane) and macros/check_endcap_overlaps_census.mac.
  G4double cassette_gap;
};

/// SUMO endcap configuration: shared parameters and per-type envelope array.
///
/// The per-module 8-corner envelopes come from include/endcap/SumoEnvelopeData.hh
/// (generated by python_helper_scripts/ods_to_envelope_header.py). See docs/endcap_geometry.md.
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
  // ~70k detections. At 0.1 um the census reports 4-9 cap<->front/back-wall overlaps.
  // A wider bisection (10 um down to 1 nm, ~283k detections) showed tracking clean at
  // EVERY value, so the overlap check is the binding constraint here, not tracking -- but
  // note it samples where neutrons convert, so a null tracking result is weaker evidence
  // than the count suggests. Going below 1 um recovers only ~0.02 % of gas volume.
  //
  // None of the five depends on cassette_gap: every one is an exact parallel offset of
  // the same envelope quad the facing surface is built from, so closing the cassette gap
  // does not erode any of them. Re-verify any change with
  // python_helper_scripts/verify_constant_thickness.py (gas clearances),
  // python_helper_scripts/check_wall_closure.py (wall_seam) + macros/check_endcap_overlaps_census.mac.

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

  /// Clearance where a haube side wall (_vlo/_vhi) or front/back wall (_ulo/_uhi) butts
  /// against the inner surface of a w-cap. Both faces are exact parallel offsets of the
  /// same inter-cassette node quad, so this holds uniformly at every corner of every
  /// cassette — it is what stops the butt joint from becoming a coincident surface.
  /// MINIMUM 1 um (see above). Realised clearance = this value exactly. This is the
  /// clearance the census is most sensitive to: it is the cap<->front/back-wall joint that
  /// reports overlaps once the value drops to 0.1 um.
  G4double wall_seam = 1. * um;

  // Phi tiling about the world −z axis (docs/endcap_geometry.md, "Frame and world placement").
  // 24 copies × 12° = 288° centre-to-centre span (276° first-to-last); 84° gap
  // on the far side of the instrument housing (no cassettes there by design).
  //
  // n_sectors is the FULL ring: slot i sits at phi_start + i*phi_step, i in [0, n_sectors).
  // Measured from the lookup table, slot i is at azimuth ~223 - 12*i deg, so slots 0..11
  // occupy x < 0 and slots 12..23 occupy x > 0.
  G4int    n_sectors     = 2; // full ring; 1 for intra-cassette checks, 24 for production
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  /// Which contiguous slice of the ring each endcap actually builds. The two endcaps are
  /// independent, so one can be full and the other a half or a quarter — the intended use is
  /// figures where the barrel interior must be visible through a missing arc.
  ///
  /// This is a BUILD SELECTION, not a change of geometry: every sector built sits exactly
  /// where it would in a full ring, so no clearance, gap or overlap property is affected, and
  /// no re-verification of the wall closure or the overlap census is needed.
  ///
  /// sector_count_* == 0 means "all n_sectors" — the default, and what every existing macro
  /// assumes. To build NO sectors on a side, use enable_frontal_endcap / enable_rear_endcap;
  /// 0 is the "all" sentinel, not "none".
  ///
  /// Recorded sector numbers are ABSOLUTE: first=12, count=12 writes sectors 13..24 into
  /// SumoLookupTablePowtex.txt and myfile_info.txt — the same numbers those azimuths carry in
  /// a full build, so tables from different builds line up row for row.
  ///
  /// EndcapDetectorBuilder rejects first < 0, count < 0, or first + count > n_sectors.
  G4int sector_first_frontal = 0;
  G4int sector_count_frontal = 0;
  G4int sector_first_rear    = 0;
  G4int sector_count_rear    = 0;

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

  G4bool enable_mantel = true;
  G4bool enable_frontal_endcap = true;
  G4bool enable_rear_endcap = true;
};

#endif
