//******************************************************************************
// DetectorConfig.hh
//
// Configuration structures for Powtex detector geometry.
//******************************************************************************
#ifndef DetectorConfig_h
#define DetectorConfig_h 1

#include "globals.hh"
#include "G4SystemOfUnits.hh"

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
  // From the IDF number of modules is 29,
  // if you see less here, it is for visualisation purposes
  G4int no_modulesM = 1;         // modules around the beam axis in mantel
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
  // From the IDF, the initial placement angle should be -36 degrees
  // if you see a different value here, it is for visualisation purposes
  G4double init_angleM = 70.;    // module ring start angle (degrees)
  G4double dthetaM = 0.469 * deg; // angular pitch between neighboring strips

  // Clearances.
  G4double margin = 10. * mm;    // internal clearance in segment side directions
  G4double marginz = 3. * mm;    // internal clearance in segment longitudinal direction
  G4double margintb = 1.5 * mm;  // reserved top/bottom clearance for studies
  G4double seg_dist = 2. * mm;   // minimum spacing between adjacent segments
};

/// Geometry primitives for one SUMO module type (SUMO1..5).
///
/// Primitive measurements come from geometry/sumo/extract/sumo_cassette_params.json (Step 1).
/// The endcap builder (Step 4) derives Al/B/gas half-dimensions from these
/// via the same carve-out chain used by MantelDetectorBuilder.
struct SumoModuleConfig
{
  /// Annotation only — equals array index + 1 in SumoConfig::modules[].
  /// Do not use for index arithmetic; use the array index directly.
  G4int    N;
  /// Number of cassettes per module type: sequence {2,3,4,6,8} for SUMO1..5.
  /// Consumed by EndcapDetectorBuilder as the cassette loop bound.
  G4int    cassettes;

  // Voxel-centre pitches.
  G4double strip_step;         ///< pitch in strip (S) direction
  /// Measured reference pitch in wire (a) direction (~ gas_height at S=0).
  /// NOT consumed by the builder: the cassette fans out, so the voxel lattice
  /// tiles with gas_height(S) as the wire pitch — a constant pitch would make
  /// the growing voxels overlap.
  G4double wire_step;
  G4double side_step;          ///< pitch in side (e) direction

  // Active-gas height linear model: gas_height(S) = gas_height_0 + slope*S
  G4double gas_height_0;       ///< gas_height at S=0
  G4double gas_height_slope;   ///< d(gas_height)/dS

  // Bilinear strip-arc model: strip_arc(S,a) = b0 + bS*S + ba*a + bSa*S*a
  G4double arc_b0;
  G4double arc_bS;
  G4double arc_ba;
  G4double arc_bSa;

  // Cassette placement within a module (phi=0 world reference frame), derived
  // from geometry/sumo/extract/endcap_placement.json (Step 2).  Cassettes are tiled azimuthally:
  //   phi_k = center_phi + (k - (cassettes-1)/2) * cassette_pitch,  k = 0..cassettes-1
  //   centroid_k = (r0 cos phi_k, r0 sin phi_k, z_center)
  // and the cassette strip axis is tilted by strip_tilt from the beam z-axis
  // toward the radial direction.  These are mean values per module type; the
  // small per-cassette variations in r and z are neglected (Step-5 verifies).
  G4double r0;             ///< mean cassette-centroid radius [length]
  G4double z_center;       ///< mean cassette-centroid z [length]
  G4double center_phi;     ///< mean cassette azimuth in phi=0 frame [angle]
  G4double cassette_pitch; ///< azimuthal pitch between cassettes [angle]
  G4double strip_tilt;     ///< strip-axis tilt from beam z toward radial [angle]
  G4double azimuthal_tilt; ///< azimuthal twist of the cassette local frame about
                           ///< the post-Rz(-90°) x-axis [angle].  NOT derived from
                           ///< XML geometry analytically; values fitted empirically by
                           ///< minimising world-centre residuals vs POWTEXsumo.xml
                           ///< (geometry/sumo/verify/_scratch_tilt_fit2.py, Step 6).
                           ///< Reduces median residual from ~11 mm to ~4–7 mm per module.
};

/// SUMO endcap configuration: shared parameters and per-type primitive arrays.
///
/// Values sourced from geometry/sumo/extract/sumo_cassette_params.json and
/// geometry/sumo/extract/endcap_geometry.md (Steps 1–2).
/// Volume-name tags for SteppingAction: "_EF_" for forward endcap, "_ER_" for rear.
struct SumoConfig
{
  // Material thicknesses (same as Mantel).
  G4double Bthick  = 1.1 * um;      ///< boron converter thickness
  G4double Althick = 300. * um;     ///< aluminium cathode thickness

  // Voxel counts per cassette side.
  G4int n_strips = 16;
  G4int n_wires  = 16;

  // Phi tiling about the world −z axis (geometry/sumo/extract/endcap_geometry.md §3–4).
  // 24 copies × 12° = 288° centre-to-centre span (276° first-to-last); 84° gap
  // on the far side of the instrument housing (no cassettes there by design).
  G4int    n_sectors     = 1; // if not 24, it is reduced for visualisation
                              // TEMP: reduced from 24 for Step-4/5 testing
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  // Endcap axial positions for the forward endcap (sample at z=0).
  // Backward endcap is Ry(180°) flip → z values negate exactly.
  G4double z_near   =  864. * mm;   ///< near face (S=0 mean)
  G4double z_center =  988. * mm;   ///< all-voxel mean
  G4double z_far    = 1112. * mm;   ///< far face (S=15 mean)

  // Per-module-type primitives: indices 0..4 → SUMO1..5.
  // Values from geometry/sumo/extract/sumo_cassette_params.json (full precision, units mm).
  SumoModuleConfig modules[5] = {
    // primitives (extract/sumo_cassette_params.json) ..............................................  | placement (extract/endcap_placement.json) .................  | fit2
    // N  cass   strip_step       wire_step        side_step        gh0              ghs              b0               bS               ba               bSa              r0           z_center      center_phi     cass_pitch     strip_tilt    azimuthal_tilt
    {1, 2, 16.03068*mm, 6.04171*mm, 5.50446*mm, 6.04052*mm, 0.130585*mm, 5.50603*mm, -0.018562*mm, 0.312821*mm, 0.0069035*mm, 186.149*mm,  986.419*mm, 164.129*deg, 4.8846*deg,  3.5386*deg,  9.2168*deg}, // SUMO1
    {2, 3, 16.60391*mm, 6.22683*mm, 7.39926*mm, 6.22875*mm, 0.133804*mm, 7.39605*mm,  0.061786*mm, 0.215749*mm, 0.0045658*mm, 311.244*mm,  990.207*mm, 166.787*deg, 3.5430*deg, 10.5072*deg,  9.0246*deg}, // SUMO2
    {3, 4, 17.48493*mm, 6.69262*mm, 8.53859*mm, 6.69265*mm, 0.149546*mm, 8.53903*mm,  0.104455*mm, 0.167504*mm, 0.0037418*mm, 445.730*mm,  992.991*mm, 167.999*deg, 2.7397*deg, 17.7756*deg,  8.3410*deg}, // SUMO3
    {4, 6, 18.56410*mm, 7.20378*mm, 7.88186*mm, 7.20286*mm, 0.158596*mm, 7.88083*mm,  0.113577*mm, 0.115324*mm, 0.0025262*mm, 592.510*mm,  989.649*mm, 168.829*deg, 1.8637*deg, 25.1142*deg,  7.8449*deg}, // SUMO4
    {5, 8, 20.25354*mm, 7.77199*mm, 7.77730*mm, 7.77217*mm, 0.172857*mm, 7.77664*mm,  0.123933*mm, 0.088211*mm, 0.0019512*mm, 758.965*mm,  984.006*mm, 169.396*deg, 1.4162*deg, 32.5028*deg,  7.4301*deg}, // SUMO5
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
