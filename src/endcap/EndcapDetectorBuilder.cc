//******************************************************************************
// EndcapDetectorBuilder.cc
//******************************************************************************
#include "endcap/EndcapDetectorBuilder.hh"

#include "endcap/SumoLookupTableWriter.hh"
#include "endcap/SumoVoxelGrid.hh"

#include "G4AssemblyVolume.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RotationMatrix.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4GenericTrap.hh"
#include "G4TwoVector.hh"
#include "G4Trd.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

#include <cmath>
#include <vector>

EndcapDetectorBuilder::EndcapDetectorBuilder(const SumoConfig& config,
                                             const PowtexMaterialsCatalog& materials,
                                             Side side,
                                             const EndcapVisualization& vis)
    : config_(config), materials_(materials), side_(side), vis_(vis)
{
  if (side_ == Side::kFrontal) {
    tag_ = PowtexDetectorIds::kEndcapFrontalTag;
    det_id_ = PowtexDetectorIds::kEndcapFrontal;
  } else {
    tag_ = PowtexDetectorIds::kEndcapRearTag;
    det_id_ = PowtexDetectorIds::kEndcapRear;
  }
}

void EndcapDetectorBuilder::Construct(G4LogicalVolume* world)
{
  G4cout << "   " << G4endl;
  G4cout << " *******The Powtex SUMO endcap detector ("
         << (side_ == Side::kFrontal ? "frontal" : "rear") << ")*******" << G4endl;
  G4cout << "   " << G4endl;

  // World voxel-centre records for the lookup table; the final size is known
  // from the config, so reserve once.
  std::size_t n_records = 0;
  for (const SumoModuleConfig& module : config_.modules) {
    n_records += static_cast<std::size_t>(module.cassettes) * config_.n_sectors *
                 config_.n_strips * config_.n_wires * 2;
  }
  std::vector<SumoVoxelRecord> records;
  records.reserve(n_records);

  G4RotationMatrix identity;  // stack object; G4Transform3D copies it
  G4Transform3D t_origin(identity, G4ThreeVector());

  G4int moduleN = 0;  // SUMO module type 1..5 (= array index + 1)
  for (const SumoModuleConfig& module : config_.modules) {
    ++moduleN;
    const G4int cass = module.cassettes;

    // Cassette template (built once) and its voxel grid.
    SumoVoxelGrid grid(module, moduleN, tag_, config_.Althick, config_.Bthick,
                       config_.n_strips, config_.n_wires,
                       config_.gas_side_margin, config_.gas_wire_margin);
    grid.Build(materials_.Gas(), vis_.gas_side0, vis_.gas_side1);

    G4AssemblyVolume* cassetteAssembly = new G4AssemblyVolume();

    // Gas voxels.
    for (G4int S = 0; S < grid.NStrips(); ++S) {
      for (G4int a = 0; a < grid.NWires(); ++a) {
        for (G4int side = 0; side < 2; ++side) {
          G4Transform3D tv(identity, grid.Center(S, a, side));
          cassetteAssembly->AddPlacedVolume(grid.Logical(S, a, side), tv);
        }
      }
    }

    // Central cathode (Al substrate + B4C converter coat on each side) and the
    // surrounding Al haube shell with an inner B4C coating.
    const G4double Gz  = grid.EnvelopeHalfZ();
    // Gas height (Y) tapers: evaluate at the near and far strip faces.
    const G4double Gy1 = grid.EnvelopeHalfY(-0.5);
    const G4double Gy2 = grid.EnvelopeHalfY(grid.NStrips() - 0.5);
    // Side direction (X): four bilinear corners of the shrunk gas fan.
    // a = -0.5 is the outer edge of the lowest wire row (y = -Gy at that face);
    // a = NWires()-0.5 is the outer edge of the highest wire row (y = +Gy).
    // Subtracting gas_side_margin makes the cavity track the shrunk gas voxels.
    const G4double m      = config_.gas_side_margin;
    const G4double Althick = config_.Althick;
    const G4double Bthick  = config_.Bthick;

    // Gas-envelope corners at the cassette strip faces (a=0/NWires so cavity x
    // equals gas outer face at every inter-wire boundary).
    const G4double G_n_lo = grid.HalfSideAt(-0.5,                 0             ) - m;
    const G4double G_n_hi = grid.HalfSideAt(-0.5,                 grid.NWires() ) - m;
    const G4double G_f_lo = grid.HalfSideAt(grid.NStrips() - 0.5, 0             ) - m;
    const G4double G_f_hi = grid.HalfSideAt(grid.NStrips() - 0.5, grid.NWires() ) - m;

    // haube_clr: explicit gap added to both cavity and B/Al corners so the gas
    // outer face sits ≥20 µm inside the cavity and ≥20 µm inside the Al shell.
    // Needed because Bthick (1.1 µm) < G4GenericTrap tessellation error (~18 µm),
    // so without haube_clr the gas corner points appear inside the haube shell.
    const G4double haube_clr = 0.030 * mm;

    // Cavity corners (= cavity inner face of haube shell).
    const G4double Gx_n_lo = G_n_lo + haube_clr;
    const G4double Gx_n_hi = G_n_hi + haube_clr;
    const G4double Gx_f_lo = G_f_lo + haube_clr;
    const G4double Gx_f_hi = G_f_hi + haube_clr;

    const G4double theta_y = std::atan((Gy2 - Gy1) / 2.0 / Gz);
    const G4double cos_gy  = std::cos(theta_y);

    const G4double By1    = Gy1 + Bthick / cos_gy;
    const G4double By2    = Gy2 + Bthick / cos_gy;
    const G4double Bx_n_lo = Gx_n_lo + Bthick;
    const G4double Bx_n_hi = Gx_n_hi + Bthick;
    const G4double Bx_f_lo = Gx_f_lo + Bthick;
    const G4double Bx_f_hi = Gx_f_hi + Bthick;
    const G4double Bz      = Gz + Bthick;

    const G4double Aly1    = By1 + Althick / cos_gy;
    const G4double Aly2    = By2 + Althick / cos_gy;
    const G4double Alx_n_lo = Bx_n_lo + Althick;
    const G4double Alx_n_hi = Bx_n_hi + Althick;
    const G4double Alx_f_lo = Bx_f_lo + Althick;
    const G4double Alx_f_hi = Bx_f_hi + Althick;
    const G4double Alz      = Bz + Althick;

    // Build a unique name suffix so G4SolidStore/LVStore entries are distinguishable
    // per module type and endcap side (avoids same-named-object warnings).
    const G4String sfx = "_" + tag_ + "_M" + std::to_string(moduleN);

    G4Trd* substrate = new G4Trd("Cathode Substrate E" + sfx,
                                  Althick / 2.0, Althick / 2.0, Gy1, Gy2, Gz);
    G4LogicalVolume* lvSubstrate =
        new G4LogicalVolume(substrate, materials_.Haube(), "Cathode Substrate E" + sfx);
    lvSubstrate->SetVisAttributes(new G4VisAttributes(vis_.cathode));

    // "Converter Cathode" prefix must be preserved: SteppingAction uses find("Converter Cathode")
    // on the origin volume name to set dd=10 (cathode converter).
    G4Trd* conv = new G4Trd("Converter Cathode E" + sfx,
                              Bthick / 2.0, Bthick / 2.0, Gy1, Gy2, Gz);
    G4LogicalVolume* lvConv =
        new G4LogicalVolume(conv, materials_.Converter(), "Converter Cathode E" + sfx);
    lvConv->SetVisAttributes(new G4VisAttributes(vis_.converter));

    cassetteAssembly->AddPlacedVolume(lvSubstrate, t_origin);
    G4Transform3D tcp(identity, G4ThreeVector( Althick / 2 + Bthick / 2, 0., 0.));
    cassetteAssembly->AddPlacedVolume(lvConv, tcp);
    G4Transform3D tcm(identity, G4ThreeVector(-(Althick / 2 + Bthick / 2), 0., 0.));
    cassetteAssembly->AddPlacedVolume(lvConv, tcm);

    // Haube: hollow Al shell around the gas, with an inner B4C coating.
    // Built as G4GenericTrap (triangulated side faces) so the x half-width tapers
    // bilinearly in both the strip (z) and wire (y) directions — the cross-term
    // arc_bSa in StripArc(S,a) makes the x-gradient-per-unit-y change along z,
    // violating G4Trap's planarity requirement, so G4GenericTrap is used instead.
    //
    // Vertex ordering: [0..3] at z=-halfZ (near strip face),
    //                  [4..7] at z=+halfZ (far strip face).
    // Each quad: low-x/low-y → high-x/low-y → high-x/high-y → low-x/high-y.
    G4GenericTrap* haubeOuter = new G4GenericTrap("haubeOuter" + sfx, Alz,
        std::vector<G4TwoVector>{
            {-Alx_n_lo, -Aly1}, {+Alx_n_lo, -Aly1}, {+Alx_n_hi, +Aly1}, {-Alx_n_hi, +Aly1},
            {-Alx_f_lo, -Aly2}, {+Alx_f_lo, -Aly2}, {+Alx_f_hi, +Aly2}, {-Alx_f_hi, +Aly2}});
    G4GenericTrap* convOuter  = new G4GenericTrap("convOuter"  + sfx, Bz,
        std::vector<G4TwoVector>{
            {-Bx_n_lo, -By1}, {+Bx_n_lo, -By1}, {+Bx_n_hi, +By1}, {-Bx_n_hi, +By1},
            {-Bx_f_lo, -By2}, {+Bx_f_lo, -By2}, {+Bx_f_hi, +By2}, {-Bx_f_hi, +By2}});
    G4GenericTrap* cavity     = new G4GenericTrap("cavity"     + sfx, Gz,
        std::vector<G4TwoVector>{
            {-Gx_n_lo, -Gy1}, {+Gx_n_lo, -Gy1}, {+Gx_n_hi, +Gy1}, {-Gx_n_hi, +Gy1},
            {-Gx_f_lo, -Gy2}, {+Gx_f_lo, -Gy2}, {+Gx_f_hi, +Gy2}, {-Gx_f_hi, +Gy2}});

    G4VSolid* haubeShell = new G4SubtractionSolid("Haube E" + sfx, haubeOuter, convOuter);

    // Central cathode stack occupies ±(Althick/2 + Bthick) along x_c; cut it out of
    // the converter shell so the B4C layer is not double-counted in that region.
    G4Box* centralCut = new G4Box("centralCut" + sfx,
                                   Althick / 2.0 + Bthick, Gy2 + 10.0 * mm, Gz + 10.0 * mm);
    G4VSolid* convShellRaw = new G4SubtractionSolid("convShellRaw" + sfx, convOuter, cavity);
    G4VSolid* convShell    = new G4SubtractionSolid("Converter Haube E" + sfx, convShellRaw, centralCut);

    G4LogicalVolume* lvHaube =
        new G4LogicalVolume(haubeShell, materials_.Haube(), "Haube E" + sfx);
    lvHaube->SetVisAttributes(new G4VisAttributes(vis_.haube));
    G4LogicalVolume* lvHaubeConv =
        new G4LogicalVolume(convShell, materials_.Converter(), "Converter Haube E" + sfx);
    lvHaubeConv->SetVisAttributes(new G4VisAttributes(vis_.converter));

    cassetteAssembly->AddPlacedVolume(lvHaube, t_origin);
    cassetteAssembly->AddPlacedVolume(lvHaubeConv, t_origin);

    // Place every (cassette, phi sector) copy by imprinting the cassette
    // assembly directly with the composed transform Rz(-phi_i) * (R_cass, centroid).
    // No nested assembly is used, so the imprint counter YY of the cassette
    // assembly is a single deterministic index: with cassette as the outer loop
    // and phi sector as the inner loop, YY = k*n_sectors + i + 1, hence
    //   cassette = (YY-1)/n_sectors,   sector = (YY-1)%n_sectors + 1.
    for (G4int k = 0; k < cass; ++k) {
      const auto& P = module.placement[k];
      // Per-cassette (R, t) from POWTEXsumo.xml via Kabsch SVD (Step 8 table).
      // G4RotationMatrix(col0, col1, col2) takes column vectors; P.R is row-major.
      const G4RotationMatrix R_cass(
          G4ThreeVector(P.R[0][0], P.R[1][0], P.R[2][0]),
          G4ThreeVector(P.R[0][1], P.R[1][1], P.R[2][1]),
          G4ThreeVector(P.R[0][2], P.R[1][2], P.R[2][2]));
      const G4ThreeVector centroid(P.t[0], P.t[1], P.t[2]);

      for (G4int i = 0; i < config_.n_sectors; ++i) {
        const G4double phi_i = config_.phi_start + i * config_.phi_step;
        G4RotationMatrix Rm;  // sector rotation about beam z (+ rear flip)
        Rm.rotateZ(-phi_i);
        if (side_ == Side::kRear) {
          Rm.rotateY(180. * deg);
        }

        // Composed cassette-local -> world transform for this (k, sector).
        const G4RotationMatrix Rfull = Rm * R_cass;
        const G4ThreeVector trans = Rm * centroid;
        G4Transform3D t3(Rfull, trans);
        cassetteAssembly->MakeImprint(world, t3, 0, false);

        // Lookup-table records (world voxel centres) for this copy.
        for (G4int S = 0; S < grid.NStrips(); ++S) {
          for (G4int a = 0; a < grid.NWires(); ++a) {
            for (G4int side = 0; side < 2; ++side) {
              const G4ThreeVector w = Rfull * grid.Center(S, a, side) + trans;
              records.push_back({det_id_, i + 1, moduleN, k, a, S, side,
                                 w.x() / mm, w.y() / mm, w.z() / mm});
            }
          }
        }
      }
    }
  }

  // Print a few generated physical-volume names to confirm the imprint decode.
  {
    G4PhysicalVolumeStore* store = G4PhysicalVolumeStore::GetInstance();
    const G4String needle = "GasLayer_" + tag_;
    G4int printed = 0;
    for (auto* pv : *store) {
      if (printed >= 4) break;
      const G4String& nm = pv->GetName();
      if (nm.find(needle) != std::string::npos) {
        G4cout << "  [endcap PV name] " << nm << G4endl;
        ++printed;
      }
    }
  }

  // Write the SUMO lookup table (appended; both endcaps share the file).
  const char* outform =
      "%4d  %4d  %4d  %4d  %4d  %4d  %4d   %9.3f  %9.3f  %9.3f\n";
  SumoLookupTableWriter writer(outform);
  writer.Write(PowtexDetectorIds::kSumoLookupTableFile, records);
}
