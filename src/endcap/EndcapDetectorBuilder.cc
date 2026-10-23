//******************************************************************************
// EndcapDetectorBuilder.cc
//******************************************************************************
#include "endcap/EndcapDetectorBuilder.hh"

#include "endcap/SumoLookupTableWriter.hh"
#include "endcap/SumoVoxelGrid.hh"
#include "endcap/SumoWorldCorners.hh"

#include "G4AssemblyVolume.hh"
#include "G4Exception.hh"
#include "G4GenericTrap.hh"
#include "G4LogicalVolume.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <string>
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
    sector_first_ = config_.sector_first_frontal;
    sector_count_ = config_.sector_count_frontal;
  } else {
    tag_ = PowtexDetectorIds::kEndcapRearTag;
    det_id_ = PowtexDetectorIds::kEndcapRear;
    sector_first_ = config_.sector_first_rear;
    sector_count_ = config_.sector_count_rear;
  }
  if (sector_count_ == 0) sector_count_ = config_.n_sectors;  // 0 = all (see SumoConfig)

  if (sector_first_ < 0 || sector_count_ < 0 ||
      sector_first_ + sector_count_ > config_.n_sectors) {
    G4ExceptionDescription msg;
    msg << "Endcap sector window [" << sector_first_ << ", "
        << sector_first_ + sector_count_ << ") does not fit the " << config_.n_sectors
        << "-slot ring. Check SumoConfig::sector_first_/sector_count_"
        << (side_ == Side::kFrontal ? "frontal" : "rear") << " in DetectorConfig.hh.";
    G4Exception("EndcapDetectorBuilder::EndcapDetectorBuilder", "Powtex_Endcap001",
                FatalException, msg);
  }
}

void EndcapDetectorBuilder::Construct(G4LogicalVolume* world)
{
  G4cout << "   " << G4endl;
  G4cout << " *******The Powtex SUMO endcap detector ("
         << (side_ == Side::kFrontal ? "frontal" : "rear") << ")*******" << G4endl;
  G4cout << "   " << G4endl;

  const G4double Althick = config_.Althick;
  const G4double Bthick = config_.Bthick;

  // World voxel-centre records for the lookup table; the final size is known
  // from the config, so reserve once.
  std::size_t n_records = 0;
  for (const SumoModuleConfig& module : config_.modules) {
    n_records += static_cast<std::size_t>(module.cassettes) * sector_count_ *
                 config_.n_strips * config_.n_wires * 2;
  }
  std::vector<SumoVoxelRecord> records;
  records.reserve(n_records);

  const G4RotationMatrix identity;

  // Optional solid dump, module-local frame, one line per placed volume: the exact
  // G4GenericTrap input this builder produced. python_helper_scripts/check_wall_closure.py
  // measures THIS instead of re-deriving the construction, so it cannot drift from the
  // builder. Enable with POWTEX_DUMP_SOLIDS=<path>; off (and free) otherwise.
  // PowtexConstruction::Construct deletes the file before each geometry build, and
  // the frontal and rear builders then both append to it.
  std::ofstream dump;
  if (const char* path = std::getenv("POWTEX_DUMP_SOLIDS")) {
    dump.open(path, std::ios::app);
    // 17 significant digits round-trips a double exactly, so any deviation the checker
    // reports is real drift rather than the dump's own quantisation.
    dump << std::setprecision(17);
  }

  G4int moduleN = 0;  // SUMO module type 1..5 (= array index + 1)
  for (const SumoModuleConfig& module : config_.modules) {
    ++moduleN;
    const G4int cass = module.cassettes;
    const G4int Nc = module.n_planes;

    // Trilinear gas voxel grid for this module type (all cassettes, module-local frame).
    SumoVoxelGrid grid(module, SumoWorldCorners(moduleN - 1), moduleN, tag_, Althick,
                       Bthick, config_.n_strips, config_.n_wires,
                       config_.gas_side_margin_inner, config_.gas_conv_gap,
                       config_.gas_wire_margin, config_.gas_strip_margin);
    grid.Build(materials_.Gas(), vis_.gas_side0, vis_.gas_side1);

    const G4int nS = grid.NStrips();
    const G4int nW = grid.NWires();
    const G4RotationMatrix R_mod = grid.ModuleRotation();  // module-local -> phi=0 world
    const G4ThreeVector origin = grid.ModuleOrigin();

    // Strip-direction (u) growth of the haube shells beyond the envelope [0,1] — exact,
    // since local z is uniform in u. Every OTHER wall face — the two THIN-direction faces,
    // the w-ends and the v-footprint edges — is a per-corner lattice-line offset of an
    // envelope quad at an exact normal distance (constant physical thickness, see
    // SumoVoxelGrid.hh), so no face position is left to a parameter-space approximation.
    const G4double pu_conv = grid.DParam(0, Bthick), pu_wall = grid.DParam(0, Bthick + Althick);

    auto trap = [&](const G4String& nm, const SumoVoxelGrid::Cell& c) {
      return new G4GenericTrap(nm, c.halfz, c.xy);
    };
    // Cell from 4 lateral (v,w) corners spanning u ∈ [uA,uB]; sh(u,i) supplies the
    // per-corner offset (⊥ local z) at each strip end.
    auto cellOf = [&](G4double uA, G4double uB, const G4double (&cv)[4],
                      const G4double (&cw)[4], auto&& sh) {
      G4ThreeVector pn[4], pf[4];
      for (G4int i = 0; i < 4; ++i) {
        pn[i] = grid.LocalCorner(uA, cv[i], cw[i]) + sh(uA, i);
        pf[i] = grid.LocalCorner(uB, cv[i], cw[i]) + sh(uB, i);
      }
      return grid.MakeCell(pn, pf);
    };

    for (G4int k = 0; k < cass; ++k) {
      G4AssemblyVolume* cassette = new G4AssemblyVolume();
      const G4String sfx = "_" + tag_ + "_M" + std::to_string(moduleN) + "_K" +
                           std::to_string(k);

      // AddPlacedVolume/MakeImprint take a non-const G4Transform3D&, so bind an lvalue.
      auto place = [&](G4LogicalVolume* lv, const G4ThreeVector& c) {
        G4Transform3D t(identity, c);
        cassette->AddPlacedVolume(lv, t);
        if (!dump.is_open()) return;
        // module cassette name  cx cy cz halfz  x0 y0 .. x7 y7   (mm, module-local).
        // Spaces in the volume name become '_' so the record stays column-parseable.
        G4String nm = lv->GetName();
        std::replace(nm.begin(), nm.end(), ' ', '_');
        const G4GenericTrap* g = static_cast<const G4GenericTrap*>(lv->GetSolid());
        dump << moduleN << ' ' << k << ' ' << nm << ' ' << c.x() / mm << ' '
             << c.y() / mm << ' ' << c.z() / mm << ' ' << g->GetZHalfLength() / mm;
        for (const G4TwoVector& v : g->GetVertices())
          dump << ' ' << v.x() / mm << ' ' << v.y() / mm;
        dump << '\n';
      };

      // ── Gas voxels ────────────────────────────────────────────────────────────────
      for (G4int S = 0; S < nS; ++S)
        for (G4int a = 0; a < nW; ++a)
          for (G4int side = 0; side < 2; ++side)
            place(grid.Logical(k, S, a, side), grid.Center(k, S, a, side));

      // ── Central cathode (Al substrate + B4C coat on each face) at the cathode node ──
      // Each part is a slab between two parallel offsets of the cathode-node plane, so
      // its thickness is exactly Althick / Bthick over the whole face.
      const G4double wc = double(2 * k + 1) / Nc;  // cathode node (cassette centre in w)
      const G4int ec = 2 * k + 1;
      auto nodeSlab = [&](G4double t_near, G4double t_far) {
        const G4double cv[4] = {0., 1., 1., 0.};
        const G4double cw[4] = {wc, wc, wc, wc};
        const G4double tt[4] = {t_near, t_near, t_far, t_far};
        return cellOf(0., 1., cv, cw, [&](G4double u, G4int i) {
          return grid.WNodeShift(ec, tt[i], u, cv[i]);
        });
      };
      const SumoVoxelGrid::Cell subC = nodeSlab(-Althick / 2, Althick / 2);
      const SumoVoxelGrid::Cell cvP = nodeSlab(Althick / 2, Althick / 2 + Bthick);
      const SumoVoxelGrid::Cell cvM = nodeSlab(-Althick / 2 - Bthick, -Althick / 2);

      G4LogicalVolume* lvSub =
          new G4LogicalVolume(trap("Cathode Substrate E" + sfx, subC), materials_.Haube(),
                              "Cathode Substrate E" + sfx);
      // "Converter Cathode" prefix required: SteppingAction sets dd=10 from it.
      G4LogicalVolume* lvCvP =
          new G4LogicalVolume(trap("Converter Cathode E" + sfx + "_P", cvP),
                              materials_.Converter(), "Converter Cathode E" + sfx + "_P");
      G4LogicalVolume* lvCvM =
          new G4LogicalVolume(trap("Converter Cathode E" + sfx + "_M", cvM),
                              materials_.Converter(), "Converter Cathode E" + sfx + "_M");
      lvSub->SetVisAttributes(new G4VisAttributes(vis_.cathode));
      lvCvP->SetVisAttributes(new G4VisAttributes(vis_.converter));
      lvCvM->SetVisAttributes(new G4VisAttributes(vis_.converter));
      place(lvSub, subC.center);
      place(lvCvP, cvP.center);
      place(lvCvM, cvM.center);

      // ── Haube: Al shell with an inner B4C lining, as 12 exact-thickness slabs ──
      // Every slab face is a parallel offset of an envelope quad at an exact normal
      // distance: the w-caps and the w-ends of the other slabs off the inter-cassette node
      // planes (half air gap, then the wall stack, inward); the v-walls and every slab's
      // v-footprint edge off the side band faces (outward); the front/back walls' own
      // faces as parameter z-slabs (exact — local z is linear in u). Side, front and back
      // walls butt against the caps' inner surfaces with a uniform wall_seam clearance.
      // This also retires the thin-walled boolean shell that defeated the vis
      // BooleanProcessor.
      const G4double w_lo = double(2 * k) / Nc, w_hi = double(2 * k + 2) / Nc;
      const G4int e_lo = 2 * k, e_hi = 2 * k + 2;
      const G4double gap2 = module.cassette_gap / 2;
      // w-end targets for the slabs that butt into a cap: just inside its Al / B4C face.
      const G4double tw_wall = gap2 + Althick + config_.wall_seam;
      const G4double tw_coat = gap2 + Althick + Bthick + config_.wall_seam;

      auto slab = [&](const G4String& nm, G4Material* mat, const G4Colour& col,
                      const SumoVoxelGrid::Cell& c) {
        G4LogicalVolume* lv = new G4LogicalVolume(trap(nm, c), mat, nm);
        lv->SetVisAttributes(new G4VisAttributes(col));
        place(lv, c.center);
      };
      // Al shell. Plain "Haube" (no "Converter") → SteppingAction dd = 20 default.
      auto wall = [&](const G4String& part, const SumoVoxelGrid::Cell& c) {
        slab("Haube E" + sfx + part, materials_.Haube(), vis_.haube, c);
      };
      // B4C lining, one shell further in. "Converter Haube" (not "Cathode") → dd = 20.
      auto coat = [&](const G4String& part, const SumoVoxelGrid::Cell& c) {
        slab("Converter Haube E" + sfx + part, materials_.Converter(), vis_.converter, c);
      };

      // w-caps: slab between the node plane's offsets at t0 (outer) and t1 (inner);
      // sgn = +1 at the low node, -1 at the high node (inward direction). Its footprint
      // edges ride the side faces' outward offset at tv, i.e. land exactly on the side
      // walls' outer surface.
      auto capSlab = [&](G4int e, G4double wn, G4double sgn, G4double t0, G4double t1,
                         G4double pu, G4double tv) {
        const G4double cv[4] = {0., 1., 1., 0.};
        const G4double cw[4] = {wn, wn, wn, wn};
        const G4double tt[4] = {sgn * t0, sgn * t0, sgn * t1, sgn * t1};
        return cellOf(-pu, 1. + pu, cv, cw, [&](G4double u, G4int i) {
          return grid.WNodeShift(e, tt[i], u, cv[i]) +
                 grid.VSideShift(G4int(cv[i]), w_lo, w_hi, tv, u, wn);
        });
      };
      wall("_wlo",
           capSlab(e_lo, w_lo, +1., gap2, gap2 + Althick, pu_wall, Bthick + Althick));
      wall("_whi",
           capSlab(e_hi, w_hi, -1., gap2, gap2 + Althick, pu_wall, Bthick + Althick));
      coat("_wlo", capSlab(e_lo, w_lo, +1., gap2 + Althick, gap2 + Althick + Bthick,
                           pu_conv, Bthick));
      coat("_whi", capSlab(e_hi, w_hi, -1., gap2 + Althick, gap2 + Althick + Bthick,
                           pu_conv, Bthick));

      // The two slab families that span the cassette in w and butt into both caps: their
      // low corners (i < 2) sit on node e_lo shifted +tw inward, their high corners on
      // node e_hi shifted -tw, per corner along its own lattice w-line.
      const G4int    ce[4] = {e_lo, e_lo, e_hi, e_hi};
      const G4double sg[4] = {+1., +1., -1., -1.};
      const G4double cwn[4] = {w_lo, w_lo, w_hi, w_hi};

      // Front/back walls (strip ends u = 0 / 1): z-slabs over the shell cross-section
      // (exact in z), their v-edges on the side walls' outer surface.
      auto zSlab = [&](G4double uA, G4double uB, G4double tv, G4double tw) {
        const G4double cv[4] = {0., 1., 1., 0.};
        return cellOf(uA, uB, cv, cwn, [&](G4double u, G4int i) {
          return grid.VSideShift(G4int(cv[i]), w_lo, w_hi, tv, u, cwn[i]) +
                 grid.WNodeShift(ce[i], sg[i] * tw, u, cv[i]);
        });
      };
      wall("_ulo", zSlab(-pu_wall, -pu_conv, Bthick + Althick, tw_wall));
      wall("_uhi", zSlab(1. + pu_conv, 1. + pu_wall, Bthick + Althick, tw_wall));
      coat("_ulo", zSlab(-pu_conv, 0., Bthick, tw_coat));
      coat("_uhi", zSlab(1., 1. + pu_conv, Bthick, tw_coat));

      // v-walls: slab between the side band face's outward offsets at t0 and t1.
      auto vSlab = [&](G4int side, G4double t0, G4double t1, G4double uA, G4double uB,
                       G4double tw) {
        const G4double cv[4] = {double(side), double(side), double(side), double(side)};
        const G4double tt[4] = {t0, t1, t1, t0};
        return cellOf(uA, uB, cv, cwn, [&](G4double u, G4int i) {
          return grid.VSideShift(side, w_lo, w_hi, tt[i], u, cwn[i]) +
                 grid.WNodeShift(ce[i], sg[i] * tw, u, cv[i]);
        });
      };
      wall("_vlo", vSlab(0, Bthick, Bthick + Althick, -pu_conv, 1. + pu_conv, tw_wall));
      wall("_vhi", vSlab(1, Bthick, Bthick + Althick, -pu_conv, 1. + pu_conv, tw_wall));
      coat("_vlo", vSlab(0, 0., Bthick, 0., 1., tw_coat));
      coat("_vhi", vSlab(1, 0., Bthick, 0., 1., tw_coat));

      // ── Imprint this cassette assembly once per phi sector (+ rear flip) ────────────
      // One assembly per cassette, imprinted once per slot in this endcap's window; the
      // cassette index travels in the volume name (_K), decoded by SteppingAction.
      //
      // j is the LOCAL imprint ordinal — G4AssemblyVolume::fImprintsCounter is a per-assembly
      // member, so it restarts at 1 for every cassette and knows nothing about the window.
      // i is the ABSOLUTE ring slot, and i+1 is the sector number recorded; SteppingAction
      // recovers it as imprint + sector_first.
      for (G4int j = 0; j < sector_count_; ++j) {
        const G4int i = sector_first_ + j;
        const G4double phi_i = config_.phi_start + i * config_.phi_step;
        G4RotationMatrix Rsec;
        Rsec.rotateZ(-phi_i);
        if (side_ == Side::kRear) Rsec.rotateY(180. * deg);

        const G4RotationMatrix Rfull = Rsec * R_mod;
        const G4ThreeVector trans = Rsec * origin;
        G4Transform3D t3(Rfull, trans);
        cassette->MakeImprint(world, t3, 0, false);

        for (G4int S = 0; S < nS; ++S)
          for (G4int a = 0; a < nW; ++a)
            for (G4int side = 0; side < 2; ++side) {
              const G4ThreeVector w = Rfull * grid.Center(k, S, a, side) + trans;
              records.push_back({det_id_, i + 1, moduleN, k, a, S, side,
                                 w.x() / mm, w.y() / mm, w.z() / mm});
            }
      }
    }
  }

  // Write the SUMO lookup table (appended; both endcaps share the file).
  const char* outform =
      "%4d  %4d  %4d  %4d  %4d  %4d  %4d   %9.3f  %9.3f  %9.3f\n";
  SumoLookupTableWriter writer(outform);
  writer.Write(PowtexDetectorIds::kSumoLookupTableFile, records);
}
