//******************************************************************************
// DetectorConfig.hh
//
// Configuration structures for Powtex detector geometry.
//******************************************************************************
#ifndef DetectorConfig_h
#define DetectorConfig_h 1

#include "globals.hh"
#include "G4SystemOfUnits.hh"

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
  G4int no_modulesM = 2;         // modules around the beam axis in matel
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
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
/// Primitive measurements come from sumo_cassette_params.json (Step 1).
/// The endcap builder (Step 4) derives Al/B/gas half-dimensions from these
/// via the same carve-out chain used by MantelDetectorBuilder.
struct SumoModuleConfig
{
  G4int    N;                  ///< module type index 1..5 (1 = innermost)
  G4int    cassettes;          ///< cassettes per module: 2,3,4,6,8

  // Voxel-centre pitches (mm).
  G4double strip_step;         ///< pitch in strip (S) direction
  G4double wire_step;          ///< pitch in wire (a) direction
  G4double side_step;          ///< pitch in side (e) direction

  // Active-gas height linear model: gas_height(S) = gas_height_0 + slope*S  [mm]
  G4double gas_height_0;       ///< gas_height at S=0
  G4double gas_height_slope;   ///< d(gas_height)/dS [mm/strip]

  // Bilinear strip-arc model: strip_arc(S,a) = b0 + bS*S + ba*a + bSa*S*a  [mm]
  G4double arc_b0;
  G4double arc_bS;
  G4double arc_ba;
  G4double arc_bSa;
};

/// SUMO endcap configuration: shared parameters and per-type primitive arrays.
///
/// Values sourced from sumo_cassette_params.json and endcap_geometry.md (Steps 1–2).
/// Volume-name tags for SteppingAction: "_EF_" for forward endcap, "_ER_" for rear.
struct SumoConfig
{
  // Material thicknesses (same as Mantel).
  G4double Bthick  = 1.1 * um;      ///< boron converter thickness
  G4double Althick = 300. * um;     ///< aluminium cathode thickness

  // Voxel counts per cassette side.
  G4int n_strips = 16;
  G4int n_wires  = 16;

  // Phi tiling about the world −z axis (endcap_geometry.md §3–4).
  G4int    n_phi     = 24;
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  // Endcap axial positions for the forward endcap (sample at z=0).
  // Backward endcap is Ry(180°) flip → z values negate exactly.
  G4double z_near   =  864. * mm;   ///< near face (S=0 mean)
  G4double z_center =  988. * mm;   ///< all-voxel mean
  G4double z_far    = 1112. * mm;   ///< far face (S=15 mean)

  // Per-module-type primitives: indices 0..4 → SUMO1..5.
  // Values from sumo_cassette_params.json (full precision, units mm).
  SumoModuleConfig modules[5] = {
    // N  cass  strip_step  wire_step  side_step  gh0      ghs        b0       bS         ba        bSa
    {1, 2, 16.03068, 6.04171, 5.50446, 6.04052, 0.130585, 5.50603, -0.018562, 0.312821, 0.0069035}, // SUMO1
    {2, 3, 16.60391, 6.22683, 7.39926, 6.22875, 0.133804, 7.39605,  0.061786, 0.215749, 0.0045658}, // SUMO2
    {3, 4, 17.48493, 6.69262, 8.53859, 6.69265, 0.149546, 8.53903,  0.104455, 0.167504, 0.0037418}, // SUMO3
    {4, 6, 18.56410, 7.20378, 7.88186, 7.20286, 0.158596, 7.88083,  0.113577, 0.115324, 0.0025262}, // SUMO4
    {5, 8, 20.25354, 7.77199, 7.77730, 7.77217, 0.172857, 7.77664,  0.123933, 0.088211, 0.0019512}, // SUMO5
  };
};

/// Top-level configuration for the Powtex detector.
struct PowtexDetectorConfig
{
  MantelConfig mantel;
  SumoConfig   sumo;
  G4bool enable_mantel = true;
  G4bool enable_frontal_endcap = false;
  G4bool enable_rear_endcap = false;
};

#endif
