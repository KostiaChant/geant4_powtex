//******************************************************************************
// DetectorConfig.hh
//
// Configuration structures for Powtex detector geometry.
//
// The defaults build the full detector. The /powtex/detector/ macro commands
// (PowtexDetectorMessenger) switch the parts on or off and choose the Mantle modules and
// endcap sectors that are built, before /run/initialize.
//******************************************************************************
#ifndef DetectorConfig_h
#define DetectorConfig_h 1

#include "globals.hh"
#include "G4SystemOfUnits.hh"

#include "endcap/SumoWorkbookData.hh"  // generated: kSumoCassettes / kSumoNPlanes
#include "PowtexShared.hh"               // detector ids, tags, output paths, voxel ID

/// Configuration for the Mantle detector geometry.
struct MantleConfig
{
  // Material thicknesses.
  G4double Bthick = 1.1 * um;     // boron converter thickness at normal incidence
  G4double Althick = 300. * um;   // aluminum cathode thickness

  // Shield and orientation.
  G4double shieldz = 5. / 2 * cm; // boron shielding half-length at detector back
  G4double tilt_theta = -10.;    // inclination angle in degrees

  // Segment/module layout.
  G4int nM = 8;                  // segments (cassettes) per module
  // 29 in the IDF; to build fewer, use the Mantle module window below
  G4int no_modulesM = 29;        // FULL ring: modules around the beam axis in mantle
  G4int n_stripsM = 192;         // strips per segment (mirrored around center)
  G4int n_wiresM = 16;           // wire layers per segment depth

  /// Contiguous slice of the module ring to build (e.g. to open the barrel for figures).
  /// Built modules sit exactly where they would in a full ring; geometry is unchanged.
  /// module_count == 0 means "all" (use enable_mantle to build none). Recorded module
  /// numbers (the sector of the voxel ID) are absolute, e.g, first=14, count=15 writes
  /// sectors 14..28. Set from a macro with /powtex/detector/mantleModules <first> <count>.
  /// MantleDetectorBuilder rejects a window that fails WindowFitsRing() (end of file).
  G4int module_first = 0;
  G4int module_count = 0;

  // Distance and angular pitch.
  G4double dist_det = 800. * mm; // sample-to-segment reference distance
  G4double dthetaM = 0.469 * deg; // angular pitch between neighboring strips

  // Clearances.
  // Distance along the segment height by which the cathode ends short of the outer surface of the
  // haube's B4C lining (the B Box), at both ends. A modelling choice with no source: CDT's manual
  // (Betriebshandbuch POWTEX Mantel, Fig. 3.3) sketches the cathode's Al carrier reaching the
  // segment's ends. The cathode ends in the unread gas beyond strips 0 and n_stripsM - 1, far from
  // the outermost strips, so the value does not change what is detected.
  G4double margin = 10. * mm;
  G4double margintb = 1.5 * mm;  // reserved top/bottom clearance for studies
  // A numerical clearance between each gas section and the haube's B4C lining,
  // measured across the segment thickness: exactly this for the gas section on the -y side
  // of the cathode (P0), Bthick more for the +y gas section (P1), which is one Bthick thinner.
  // Along the depth, the first and last wire layers and the cathode end this far from the
  // front and back lining.
  G4double gas_conv_gap = 1. * um;
  // Air gap between adjacent segments' haube walls at the outer face (the wedge-shaped
  // segment is thickest there), measured point-to-line in the cross-section perpendicular
  // to the beam: from one segment's outer corner to the neighbour's side wall.
  // Pitch = asin((2*Alx2 + seg_dist) / (dist_det + 2*Alz)).
  // Verify changes with macros/check_mantle_overlaps.mac (set n_stripsM to ~4 first).
  G4double seg_dist = 0.4 * mm;
};

/// Parameters for one SUMO module type (SUMO1..5). The gas voxels are trilinear cells of
/// 8 world-frame corners from SumoWorldCorners (see docs/endcap_geometry.md).
struct SumoTypeConfig
{
  /// Label only (= array index + 1); don't use for indexing.
  G4int    N;
  /// Cassettes per SUMO module type: {2,3,4,6,8} for SUMO1..5.
  G4int    cassettes;
  /// Anode planes (= 2 * cassettes); cassette k occupies planes {2k, 2k+1}.
  G4int    n_planes;
};

/// SUMO endcap configuration: shared parameters and the per-type array.
/// See docs/endcap_geometry.md.
struct SumoConfig
{
  // Material thicknesses (same as Mantle).
  G4double Bthick  = 1.1 * um;      ///< boron converter thickness
  G4double Althick = 300. * um;     ///< aluminium cathode thickness

  // Voxel counts per cassette side.
  G4int n_strips = 16;
  G4int n_wires  = 16;

  // Numerical clearances: no physics, they only keep volume faces from coinciding
  // (Geant4 treats a point within kCarTolerance/2 = 0.5 pm of a face as lying on it;
  // kCarTolerance = 1e-9 mm by default).
  // Minimum 1 um each; at 0.1 um the overlap census reports cap/wall overlaps.
  // Verify changes with verify_constant_thickness.py, check_wall_closure.py and
  // macros/check_endcap_overlaps_census.mac.

  /// Gap between gas plane and the central-cathode B4C surface.
  G4double gas_side_margin_inner = 1. * um;

  /// Gap between gas plane and the haube's B4C lining.
  G4double gas_conv_gap = 1. * um;

  /// Each gas voxel's two faces that bound it along the wire direction (y_c) are moved
  /// inward by this distance, leaving a gap between voxels of neighbouring wires. That
  /// gap is nominally 2x this value; at the default it varies 1.67..2.36 um.
  G4double gas_wire_margin = 1. * um;

  /// Each gas voxel's two faces that bound it along the strip direction (z_c) are moved
  /// inward by this distance, leaving a gap between voxels of neighbouring strips of
  /// exactly 2x this value.
  G4double gas_strip_margin = 1. * um;

  /// Gap where haube side/front/back walls butt against a p-cap. The most
  /// overlap-sensitive clearance.
  G4double wall_seam = 1. * um;

  // Phi is the azimuthal angle about the beam axis, measured from the workbook's
  // reference sector (phi = 0); not the textbook cylindrical phi. Seen from the sample
  // (world origin), phi increases counter-clockwise on both endcaps: about world -z on
  // the frontal endcap (z > 0), about +z on the rear one (z < 0, the frontal turned
  // 180 deg about y). Slot i sits at phi_start + i*phi_step; 24 x 12 deg leaves an
  // 84 deg gap. Slots 0..11 (and phi = 0) lie at x < 0 on the frontal endcap, at x > 0
  // on the rear; slots 12..23 on the opposite side.
  G4int    n_sectors     = 24; // full ring
  G4double phi_start = -60. * deg;  ///< first phi copy angle
  G4double phi_step  =  12. * deg;  ///< step between copies

  /// Contiguous slice of the ring each endcap builds (independently; e.g. for figures).
  /// Built sectors sit where they would in a full ring; geometry is unchanged.
  /// sector_count_* == 0 means "all" (use enable_*_endcap to build none). Recorded sector
  /// numbers are absolute: first=12, count=12 writes sectors 12..23. Set from a macro with
  /// /powtex/detector/endcapSectors frontal|rear|both <first> <count>.
  /// EndcapDetectorBuilder rejects a window that fails WindowFitsRing() (end of file).
  G4int sector_first_frontal = 0;
  G4int sector_count_frontal = 0;
  G4int sector_first_rear    = 0;
  G4int sector_count_rear    = 0;

  // Indices 0..4 = SUMO1..5; counts come from SumoWorkbookData (generated).
  SumoTypeConfig types[5] = {
    // N, cassettes,                         n_planes
    {1, SumoWorkbookData::kSumoCassettes[0], SumoWorkbookData::kSumoNPlanes[0]},
    {2, SumoWorkbookData::kSumoCassettes[1], SumoWorkbookData::kSumoNPlanes[1]},
    {3, SumoWorkbookData::kSumoCassettes[2], SumoWorkbookData::kSumoNPlanes[2]},
    {4, SumoWorkbookData::kSumoCassettes[3], SumoWorkbookData::kSumoNPlanes[3]},
    {5, SumoWorkbookData::kSumoCassettes[4], SumoWorkbookData::kSumoNPlanes[4]},
  };

  /// Uniform air gap between adjacent cassettes' haube walls, per SUMO module type
  /// (indices 0..4 = SUMO1..5, as in types[]). Minimum 1 um. Larger gaps thin the gas planes.
  /// Verify changes with check_wall_closure.py (reports the thinnest gas plane) and
  /// macros/check_endcap_overlaps_census.mac.
  G4double cassette_gap[5] = {1.*um, 1.*um, 1.*um, 1.*um, 1.*um};

};

/// Top-level configuration for the Powtex detector.
struct PowtexDetectorConfig
{
  MantleConfig mantle;
  SumoConfig   sumo;

  G4bool enable_mantle = true;
  G4bool enable_frontal_endcap = true;
  G4bool enable_rear_endcap = true;
};

/// True if the window [first, first + count) lies inside a ring of ringSize slots (Mantle
/// modules or endcap sectors). count 0 = the whole ring, so it needs first 0. Checked by
/// PowtexDetectorMessenger for the macro commands and by both builders.
inline G4bool WindowFitsRing(G4int first, G4int count, G4int ringSize)
{
  const G4int built = (count == 0) ? ringSize : count;
  return first >= 0 && count >= 0 && first + built <= ringSize;
}

#endif
