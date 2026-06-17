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
                       config_.n_strips, config_.n_wires);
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
    // Side direction (X) is constant — no taper — so a single half-width suffices.
    const G4double Gx  = grid.HalfSide();

    const G4double Althick = config_.Althick;
    const G4double Bthick  = config_.Bthick;

    // Y taper angle (real); X has none (Gx1 == Gx2), so only cos_gy is needed.
    const G4double theta_y = std::atan((Gy2 - Gy1) / 2.0 / Gz);
    const G4double cos_gy  = std::cos(theta_y);

    const G4double By1 = Gy1 + Bthick / cos_gy;
    const G4double By2 = Gy2 + Bthick / cos_gy;
    const G4double Bx  = Gx  + Bthick;
    const G4double Bz  = Gz  + Bthick;

    const G4double Aly1 = By1 + Althick / cos_gy;
    const G4double Aly2 = By2 + Althick / cos_gy;
    const G4double Alx  = Bx  + Althick;
    const G4double Alz  = Bz  + Althick;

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
    G4Trd* haubeOuter = new G4Trd("haubeOuter" + sfx, Alx, Alx, Aly1, Aly2, Alz);
    G4Trd* convOuter  = new G4Trd("convOuter"  + sfx, Bx,  Bx,  By1,  By2,  Bz);
    G4Trd* cavity     = new G4Trd("cavity"     + sfx, Gx,  Gx,  Gy1,  Gy2,  Gz);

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
      const G4double phi_k =
          module.center_phi + (k - (cass - 1) / 2.0) * module.cassette_pitch;
      const G4double T = module.strip_tilt;
      const G4double A = module.azimuthal_tilt;

      // R_cass (cassette-local -> phi=0 world) = Rz(phi_k)*Ry(T)*Rx(A)*Rz(-90deg).
      // G4 rotate*() pre-multiplies (left-multiplies), so the call order is the
      // reverse of the matrix product order: rotateZ first makes it the rightmost
      // (innermost) factor, rotateZ(phi_k) last makes it the leftmost (outermost).
      // A (azimuthal_tilt) is fitted empirically vs POWTEXsumo.xml (Step 6).
      G4RotationMatrix R_cass;
      R_cass.rotateZ(-90. * deg);
      R_cass.rotateX(A);           // inserts Rx(azim_tilt) between Rz(-90) and Ry(T)
      R_cass.rotateY(T);
      R_cass.rotateZ(phi_k);

      const G4ThreeVector centroid(module.r0 * std::cos(phi_k),
                                   module.r0 * std::sin(phi_k),
                                   module.z_center);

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
