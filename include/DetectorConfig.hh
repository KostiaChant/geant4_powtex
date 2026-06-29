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
  G4int no_modulesM = 1;        // modules around the beam axis in mantel
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
  // From the IDF, the initial placement angle should be -36 degrees
  // if you see a different value here, it is for visualisation purposes
  G4double init_angleM = -36.;    // module ring start angle (degrees)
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

  // ── Analytic placement model (Steps 2–6; superseded by 'placement[]' below) ──────
  // No longer read by EndcapDetectorBuilder after Step 8.  Kept as geometry reference
  // and as inversion inputs for geometry/sumo/extract/extract_cassette_table.py.
  //   phi_k = center_phi + (k - (cassettes-1)/2) * cassette_pitch
  //   centroid_k = (r0 cos phi_k, r0 sin phi_k, z_center)
  //   R_cass = Rz(phi_k)·Ry(strip_tilt)·Rx(azimuthal_tilt)·Rz(-90°)
  G4double r0;             ///< mean cassette-centroid radius [length]
  G4double z_center;       ///< mean cassette-centroid z [length]
  G4double center_phi;     ///< mean cassette azimuth in phi=0 frame [angle]
  G4double cassette_pitch; ///< azimuthal pitch between cassettes [angle]
  G4double strip_tilt;     ///< strip-axis tilt from beam z toward radial [angle]
  G4double azimuthal_tilt; ///< azimuthal twist; fitted vs POWTEXsumo.xml (Step 6)

  // ── Per-cassette placement table (Step 8) ────────────────────────────────────────
  // Exact rigid transforms from POWTEXsumo.xml via Kabsch SVD
  // (geometry/sumo/extract/extract_cassette_table.py).
  //   p_phi0 = R @ v_local + t  (phi=0 world frame, forward endcap reference; mm)
  // Rear endcap and 24-sector ring are applied on top by the builder unchanged.
  // Remaining ~1.2 mm median residual is SumoVoxelGrid shape-model floor, not drift.
  struct CassettePlacement {
    G4double R[3][3];  ///< cassette-local -> phi=0 world rotation
    G4double t[3];     ///< cassette centroid in phi=0 world frame [mm]
  };
  CassettePlacement placement[8];  ///< index 0..cassettes-1 (max 8 for SUMO5)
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

  // Gas-voxel clearance margins (shared across all five SUMO module types).
  // Promote to SumoModuleConfig if per-module tuning is needed.

  /// Side-direction (x_c) half-width reduction applied to the OUTER (neighbour-
  /// facing) gas face only. This is the overlap-limited face: with the fan-hugging
  /// G4GenericTrap haube (fix_overlaps.md §13), 0.60 mm is the measured minimum that
  /// pulls every haube far enough inward to eliminate ALL gas-involved inter-cassette
  /// overlaps (gas↔neighbour-haube → 0 at n_sectors=1 and 3); 0.50 mm leaves ≤148 µm.
  /// Re-tune via macros/check_endcap_overlaps.mac if the cassette geometry or
  /// placement changes. The inner (cathode-facing) face uses gas_side_margin_inner.
  G4double gas_side_margin_outer = 0.60 * mm;

  /// Side-direction (x_c) half-width reduction applied to the INNER (cathode-facing)
  /// gas face. Unlike the outer face this has no neighbour and no overlap role: the
  /// gas physically abuts its own B4C converter (as on the Mantel), so this is just a
  /// small clearance epsilon (10 µm) — > 0 to avoid a touching-surface contact with
  /// the central converter, ≪ the ~61 µm Mantel structural baseline, comparable to
  /// the 5 µm gas_wire_margin. See plan_gas_recovery.md.
  G4double gas_side_margin_inner = 0.01 * mm;

  /// Wire-direction (y_c) half-height reduction applied symmetrically to each gas
  /// voxel. Converts the exact (floating-point-noisy) face-to-face contact between
  /// adjacent wire rows into a sub-µm gap (eliminates Type 1 §14.1 wire-wire
  /// numerical overlaps). Mirrors the existing 0.1 mm strip gap in SumoVoxelGrid.
  G4double gas_wire_margin = 0.005 * mm;

  // Phi tiling about the world −z axis (geometry/sumo/extract/endcap_geometry.md §3–4).
  // 24 copies × 12° = 288° centre-to-centre span (276° first-to-last); 84° gap
  // on the far side of the instrument housing (no cassettes there by design).
  G4int    n_sectors     = 1; // sectors built; 1 for intra-cassette checks, 24 for production
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  // Endcap axial positions for the forward endcap (sample at z=0).
  // Backward endcap is Ry(180°) flip → z values negate exactly.
  G4double z_near   =  864. * mm;   ///< near face (S=0 mean)
  G4double z_center =  988. * mm;   ///< all-voxel mean
  G4double z_far    = 1112. * mm;   ///< far face (S=15 mean)

  // Per-module-type primitives: indices 0..4 → SUMO1..5.
  // Values from geometry/sumo/extract/sumo_cassette_params.json (full precision, units mm).
  // placement[] from geometry/sumo/extract/extract_cassette_table.py (Step 8).
  SumoModuleConfig modules[5] = {
    // N  cass   strip_step       wire_step        side_step        gh0              ghs              b0               bS               ba               bSa              r0           z_center      center_phi     cass_pitch     strip_tilt    azimuthal_tilt
    {1, 2, 16.03068*mm, 6.04171*mm, 5.50446*mm, 6.04052*mm, 0.130585*mm, 5.50603*mm, -0.018562*mm, 0.312821*mm, 0.0069035*mm, 186.149*mm,  986.419*mm, 164.129*deg, 4.8846*deg,  3.5386*deg,  9.2168*deg,
     {  // placement[2] — SUMO1
       {{{0.2038289473,-0.9789325914,-0.0120308692},{0.9635289801,0.1984148665,0.1795645990},{-0.1733945349,-0.0481925543,0.9836726147}},{-177.543840*mm, 58.761684*mm, 985.025461*mm}},
       {{{0.1027985755,-0.9946202295,-0.0127691785},{0.9794806588,0.0989799748,0.1755579779},{-0.1733496233,-0.0305542734,0.9843862781}},{-180.216913*mm, 43.027991*mm, 987.812336*mm}}
     }},
    {2, 3, 16.60391*mm, 6.22683*mm, 7.39926*mm, 6.22875*mm, 0.133804*mm, 7.39605*mm,  0.061786*mm, 0.215749*mm, 0.0045658*mm, 311.244*mm,  990.207*mm, 166.787*deg, 3.5430*deg, 10.5072*deg,  9.0246*deg,
     {  // placement[3] — SUMO2
       {{{0.2201702695,-0.9658706100,-0.1364515195},{0.9599307337,0.1896724373,0.2062943357},{-0.1733725435,-0.1764038867,0.9689291150}},{-299.084936*mm, 90.031643*mm, 987.432438*mm}},
       {{{0.1528168642,-0.9784371998,-0.1389519772},{0.9728649605,0.1242258818,0.1951965650},{-0.1737261486,-0.1650108368,0.9708710774}},{-302.608764*mm, 71.089341*mm, 990.206715*mm}},
       {{{0.0862506068,-0.9862182275,-0.1411893786},{0.9811251681,0.0594626852,0.1840043306},{-0.1730729251,-0.1543949380,0.9727322169}},{-306.132335*mm, 52.146590*mm, 992.980641*mm}}
     }},
    {3, 4, 17.48493*mm, 6.69262*mm, 8.53859*mm, 6.69265*mm, 0.149546*mm, 8.53903*mm,  0.104455*mm, 0.167504*mm, 0.0037418*mm, 445.730*mm,  992.991*mm, 167.999*deg, 2.7397*deg, 17.7756*deg,  8.3410*deg,
     {  // placement[4] — SUMO3
       {{{0.2296871505,-0.9379681915,-0.2597296377},{0.9579059556,0.1706421221,0.2308623971},{-0.1722207685,-0.3018226930,0.9376796195}},{-428.785905*mm,123.844900*mm, 987.999111*mm}},
       {{{0.1794180154,-0.9479582186,-0.2630292597},{0.9685148481,0.1232979529,0.2162789955},{-0.1725924820,-0.2935520917,0.9402334841}},{-433.171997*mm,102.981270*mm, 991.327061*mm}},
       {{{0.1291494289,-0.9552731606,-0.2660331063},{0.9765225711,0.0758761775,0.2016097065},{-0.1724067663,-0.2858251114,0.9426451679}},{-437.557681*mm, 82.117901*mm, 994.654990*mm}},
       {{{0.0792655595,-0.9599482700,-0.2687308877},{0.9819583772,0.0287624881,0.1868969361},{-0.1716820216,-0.2786970366,0.9449091201}},{-441.943263*mm, 61.254269*mm, 997.983447*mm}}
     }},
    {4, 6, 18.56410*mm, 7.20378*mm, 7.88186*mm, 7.20286*mm, 0.158596*mm, 7.88083*mm,  0.113577*mm, 0.115324*mm, 0.0025262*mm, 592.510*mm,  989.649*mm, 168.829*deg, 1.8637*deg, 25.1142*deg,  7.8449*deg,
     {  // placement[6] — SUMO4
       {{{0.2377156021,-0.8951722220,-0.3770384404},{0.9557863216,0.1463949185,0.2550314399},{-0.1731005490,-0.4209931363,0.8903937214}},{-569.752090*mm,161.610229*mm, 982.930060*mm}},
       {{{0.2039518064,-0.9020123558,-0.3804962164},{0.9634768735,0.1160438555,0.2413423665},{-0.1735395486,-0.4158215166,0.8927353983}},{-574.009549*mm,142.792631*mm, 985.617737*mm}},
       {{{0.1701558763,-0.9076296352,-0.3837387431},{0.9699882785,0.0856295438,0.2275748684},{-0.1736943213,-0.4109452840,0.8949604775}},{-578.266738*mm,123.975037*mm, 988.305177*mm}},
       {{{0.1364488797,-0.9120280866,-0.3867641043},{0.9753235213,0.0552737034,0.2137494949},{-0.1735676584,-0.4063860073,0.8970644799}},{-582.523814*mm,105.157265*mm, 990.992736*mm}},
       {{{0.1029497806,-0.9152281736,-0.3895622325},{0.9794981549,0.0250998708,0.1998833686},{-0.1731609287,-0.4021534369,0.8990483335}},{-586.780880*mm, 86.339911*mm, 993.679767*mm}},
       {{{0.0697623639,-0.9172576912,-0.3921371451},{0.9825376068,-0.0047907061,0.1860024203},{-0.1724907644,-0.3982654607,0.9009059657}},{-591.038191*mm, 67.522132*mm, 996.367051*mm}}
     }},
    {5, 8, 20.25354*mm, 7.77199*mm, 7.77730*mm, 7.77217*mm, 0.172857*mm, 7.77664*mm,  0.123933*mm, 0.088211*mm, 0.0019512*mm, 758.965*mm,  984.006*mm, 169.396*deg, 1.4162*deg, 32.5028*deg,  7.4301*deg,
     {  // placement[8] — SUMO5
       {{{0.2422686223,-0.8391439123,-0.4869737252},{0.9546777654,0.1167356101,0.2737940129},{-0.1729054043,-0.5312346862,0.8293934105}},{-729.270006*mm,203.258003*mm, 975.630995*mm}},
       {{{0.2168221297,-0.8440320337,-0.4905079920},{0.9606965822,0.0952609119,0.2607440039},{-0.1733500533,-0.5277644217,0.8315133638}},{-733.715510*mm,184.987930*mm, 978.023809*mm}},
       {{{0.1913563917,-0.8482207255,-0.4938667150},{0.9660432957,0.0737576968,0.2476290635},{-0.1736176324,-0.5244820330,0.8335319519}},{-738.160669*mm,166.717900*mm, 980.416915*mm}},
       {{{0.1659200818,-0.8517129408,-0.4970468720},{0.9707218596,0.0522841089,0.2344471011},{-0.1736939771,-0.5213937461,0.8354513534}},{-742.606369*mm,148.447987*mm, 982.809453*mm}},
       {{{0.1405690532,-0.8545154129,-0.5000437485},{0.9747330490,0.0308877688,0.2212270980},{-0.1735967293,-0.5185068513,0.8372662783}},{-747.051547*mm,130.177810*mm, 985.202071*mm}},
       {{{0.1153476264,-0.8566382912,-0.5028575972},{0.9780869244,0.0096170596,0.2079747113},{-0.1733230898,-0.5158278300,0.8389760165}},{-751.496924*mm,111.907815*mm, 987.595118*mm}},
       {{{0.0903084268,-0.8580954016,-0.5054865674},{0.9807933196,-0.0114792657,0.1947118146},{-0.1728839274,-0.5133619660,0.8405775630}},{-755.942341*mm, 93.637485*mm, 989.987813*mm}},
       {{{0.0655038552,-0.8589020626,-0.5079335505},{0.9828683472,-0.0323460581,0.1814484628},{-0.1722761071,-0.5111173831,0.8420688592}},{-760.387688*mm, 75.367378*mm, 992.380411*mm}}
     }},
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
