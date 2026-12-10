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
#include <cstdio>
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
  for (const SumoTypeConfig& typeConfig : config_.types) {
    n_records += static_cast<std::size_t>(typeConfig.cassettes) * sector_count_ *
                 config_.n_strips * config_.n_wires * 2;
  }
  std::vector<SumoVoxelRecord> records;
  records.reserve(n_records);

  const G4RotationMatrix identity;

  // Optional solid dump, SUMO type frame, one line per placed volume: the exact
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

  G4int sumoT = 0;  // SUMO type 1..5 (= array index + 1)
  for (const SumoTypeConfig& typeConfig : config_.types) {
    ++sumoT;
    const G4int n_cassettes = typeConfig.cassettes;
    const G4int n_planes = typeConfig.n_planes;

    // Trilinear gas voxel grid for this SUMO type (all cassettes, SUMO type frame).
    SumoVoxelGrid grid(typeConfig, SumoWorldCorners(sumoT - 1), sumoT, tag_, Althick,
                       Bthick, config_.n_strips, config_.n_wires, config_.cassette_gap[sumoT - 1],
                       config_.gas_side_margin_inner, config_.gas_conv_gap,
                       config_.gas_wire_margin, config_.gas_strip_margin);
    grid.Build(materials_.Gas(), vis_.gas_side0, vis_.gas_side1);

    const G4int nS = grid.NStrips();
    const G4int nW = grid.NWires();
    const G4RotationMatrix R_sumo_type = grid.SumoTypeRotation();  // SUMO type frame -> phi=0 world
    const G4ThreeVector origin = grid.SumoTypeOrigin();

    // Strip-direction (s) growth of the haube shells beyond the envelope [0,1] — exact,
    // since local z is uniform in s. Every OTHER wall face — the two THIN-direction faces,
    // the p-ends and the w-footprint edges — is a per-corner lattice-line offset of an
    // envelope quad at an exact normal distance (constant physical thickness, see
    // SumoVoxelGrid.hh), so no face position is left to a parameter-space approximation.
    const G4double ds_conv = grid.DParam(0, Bthick), ds_wall = grid.DParam(0, Bthick + Althick);

    auto trap = [&](const G4String& nm, const SumoVoxelGrid::Cell& c) {
      return new G4GenericTrap(nm, c.halfz, c.xy);
    };
    // Cell from 4 lateral (w,p) corners spanning s ∈ [sA,sB]; sh(s,i) supplies the
    // per-corner offset (⊥ local z) at each strip end.
    auto cellOf = [&](G4double sA, G4double sB, const G4double (&cw)[4],
                      const G4double (&cp)[4], auto&& sh) {
      G4ThreeVector pn[4], pf[4];
      for (G4int i = 0; i < 4; ++i) {
        pn[i] = grid.LocalCorner(sA, cw[i], cp[i]) + sh(sA, i);
        pf[i] = grid.LocalCorner(sB, cw[i], cp[i]) + sh(sB, i);
      }
      return grid.MakeCell(pn, pf);
    };

    for (G4int K = 0; K < n_cassettes; ++K) {
      G4AssemblyVolume* cassette = new G4AssemblyVolume();
      char sfx_buf[32];
      std::snprintf(sfx_buf, sizeof(sfx_buf), "_%s_T%d_C%02d", tag_.c_str(), sumoT, K);
      const G4String sfx = sfx_buf;

      // AddPlacedVolume/MakeImprint take a non-const G4Transform3D&, so bind an lvalue.
      auto place = [&](G4LogicalVolume* lv, const G4ThreeVector& c) {
        G4Transform3D t(identity, c);
        cassette->AddPlacedVolume(lv, t);
        if (!dump.is_open()) return;
        // type cassette name  cx cy cz halfz  x0 y0 .. x7 y7   (mm, SUMO type frame).
        // Spaces in the volume name become '_' so the record stays column-parseable.
        G4String nm = lv->GetName();
        std::replace(nm.begin(), nm.end(), ' ', '_');
        const G4GenericTrap* g = static_cast<const G4GenericTrap*>(lv->GetSolid());
        dump << sumoT << ' ' << K << ' ' << nm << ' ' << c.x() / mm << ' '
             << c.y() / mm << ' ' << c.z() / mm << ' ' << g->GetZHalfLength() / mm;
        for (const G4TwoVector& v : g->GetVertices())
          dump << ' ' << v.x() / mm << ' ' << v.y() / mm;
        dump << '\n';
      };

      // ── Gas voxels ────────────────────────────────────────────────────────────────
      for (G4int S = 0; S < nS; ++S)
        for (G4int W = 0; W < nW; ++W)
          for (G4int side = 0; side < 2; ++side)
            place(grid.Logical(K, S, W, side), grid.Center(K, S, W, side));

      // ── Central cathode (Al substrate + B4C coat on each face) at the cathode node ──
      // Each part is a slab between two offsets of the cathode-node surface. At each
      // point of a slab face, the distance to the other face along the local normal at
      // that point is Althick / Bthick to within 1e-5 relative (docs/thickness_proof.md §5).
      const G4double pc = double(2 * K + 1) / n_planes;  // cathode node (cassette centre in p)
      const G4int Pc = 2 * K + 1;
      auto nodeSlab = [&](G4double t_near, G4double t_far) {
        const G4double cw[4] = {0., 1., 1., 0.};
        const G4double cp[4] = {pc, pc, pc, pc};
        const G4double tt[4] = {t_near, t_near, t_far, t_far};
        return cellOf(0., 1., cw, cp, [&](G4double s, G4int i) {
          return grid.PlaneNodeShift(Pc, tt[i], s, cw[i]);
        });
      };
      const SumoVoxelGrid::Cell subC = nodeSlab(-Althick / 2, Althick / 2);
      const SumoVoxelGrid::Cell cvP = nodeSlab(Althick / 2, Althick / 2 + Bthick);
      const SumoVoxelGrid::Cell cvM = nodeSlab(-Althick / 2 - Bthick, -Althick / 2);

      G4LogicalVolume* lvSub =
          new G4LogicalVolume(trap("Cathode Substrate" + sfx, subC), materials_.Haube(),
                              "Cathode Substrate" + sfx);
      // "Converter Cathode" prefix required: EventAction sets dd=10 from it.
      // _P1: the coat facing anode plane 2K+1 (+p side of the cathode); _P0: plane 2K (-p).
      G4LogicalVolume* lvCvP =
          new G4LogicalVolume(trap("Converter Cathode" + sfx + "_P1", cvP),
                              materials_.Converter(), "Converter Cathode" + sfx + "_P1");
      G4LogicalVolume* lvCvM =
          new G4LogicalVolume(trap("Converter Cathode" + sfx + "_P0", cvM),
                              materials_.Converter(), "Converter Cathode" + sfx + "_P0");
      lvSub->SetVisAttributes(new G4VisAttributes(vis_.cathode));
      lvCvP->SetVisAttributes(new G4VisAttributes(vis_.converter));
      lvCvM->SetVisAttributes(new G4VisAttributes(vis_.converter));
      place(lvSub, subC.center);
      place(lvCvP, cvP.center);
      place(lvCvM, cvM.center);

      // ── Haube: Al shell with an inner B4C lining, as 12 slabs (6 Al + 6 B4C) ──
      // Each slab face is offset from an envelope face by an exact normal distance:
      //   - caps (p):          from the node planes between cassettes, inward
      //   - side walls (w):    from the side faces, outward
      //   - front/back (s):    at fixed local z
      // Side, front and back walls stop wall_seam short of the caps.
      const G4double p_lo = double(2 * K) / n_planes, p_hi = double(2 * K + 2) / n_planes;
      const G4int P_lo = 2 * K, P_hi = 2 * K + 2;
      const G4double gap2 = config_.cassette_gap[sumoT - 1] / 2;
      // p-end targets for the slabs that butt into a cap: just inside its Al / B4C face.
      const G4double tp_wall = gap2 + Althick + config_.wall_seam;
      const G4double tp_coat = gap2 + Althick + Bthick + config_.wall_seam;

      auto slab = [&](const G4String& nm, G4Material* mat, const G4Colour& col,
                      const SumoVoxelGrid::Cell& c) {
        G4LogicalVolume* lv = new G4LogicalVolume(trap(nm, c), mat, nm);
        lv->SetVisAttributes(new G4VisAttributes(col));
        place(lv, c.center);
      };
      // Al shell. Plain "Haube" (no "Converter") → EventAction dd = 20 default.
      auto wall = [&](const G4String& part, const SumoVoxelGrid::Cell& c) {
        slab("Haube" + sfx + part, materials_.Haube(), vis_.haube, c);
      };
      // B4C lining, one shell further in. "Converter Haube" (not "Cathode") → dd = 20.
      auto coat = [&](const G4String& part, const SumoVoxelGrid::Cell& c) {
        slab("Converter Haube" + sfx + part, materials_.Converter(), vis_.converter, c);
      };

      // p-caps: slab between the node plane's offsets at t0 (outer) and t1 (inner);
      // sgn = +1 at the low node, -1 at the high node (inward direction). Its footprint
      // edges ride the side faces' outward offset at tw, i.e. land exactly on the side
      // walls' outer surface.
      auto capSlab = [&](G4int P, G4double p_node, G4double sgn, G4double t0, G4double t1,
                         G4double ds, G4double tw) {
        const G4double cw[4] = {0., 1., 1., 0.};
        const G4double cp[4] = {p_node, p_node, p_node, p_node};
        const G4double tt[4] = {sgn * t0, sgn * t0, sgn * t1, sgn * t1};
        return cellOf(-ds, 1. + ds, cw, cp, [&](G4double s, G4int i) {
          return grid.PlaneNodeShift(P, tt[i], s, cw[i]) +
                 grid.WireSideShift(G4int(cw[i]), p_lo, p_hi, tw, s, p_node);
        });
      };
      wall("_plo",
           capSlab(P_lo, p_lo, +1., gap2, gap2 + Althick, ds_wall, Bthick + Althick));
      wall("_phi",
           capSlab(P_hi, p_hi, -1., gap2, gap2 + Althick, ds_wall, Bthick + Althick));
      coat("_plo", capSlab(P_lo, p_lo, +1., gap2 + Althick, gap2 + Althick + Bthick,
                           ds_conv, Bthick));
      coat("_phi", capSlab(P_hi, p_hi, -1., gap2 + Althick, gap2 + Althick + Bthick,
                           ds_conv, Bthick));

      // The two slab families that span the cassette in p and butt into both caps: their
      // low corners (i < 2) sit on node P_lo shifted +tp inward, their high corners on
      // node P_hi shifted -tp, per corner along its own lattice p-line.
      const G4int    cP[4] = {P_lo, P_lo, P_hi, P_hi};
      const G4double sg[4] = {+1., +1., -1., -1.};
      const G4double cpn[4] = {p_lo, p_lo, p_hi, p_hi};

      // Front/back walls (strip ends s = 0 / 1): z-slabs over the shell cross-section
      // (exact in z), their w-edges on the side walls' outer surface.
      auto zSlab = [&](G4double sA, G4double sB, G4double tw, G4double tp) {
        const G4double cw[4] = {0., 1., 1., 0.};
        return cellOf(sA, sB, cw, cpn, [&](G4double s, G4int i) {
          return grid.WireSideShift(G4int(cw[i]), p_lo, p_hi, tw, s, cpn[i]) +
                 grid.PlaneNodeShift(cP[i], sg[i] * tp, s, cw[i]);
        });
      };
      wall("_slo", zSlab(-ds_wall, -ds_conv, Bthick + Althick, tp_wall));
      wall("_shi", zSlab(1. + ds_conv, 1. + ds_wall, Bthick + Althick, tp_wall));
      coat("_slo", zSlab(-ds_conv, 0., Bthick, tp_coat));
      coat("_shi", zSlab(1., 1. + ds_conv, Bthick, tp_coat));

      // Wire-side walls: slab between the side band face's outward offsets at t0 and t1.
      auto sideSlab = [&](G4int side, G4double t0, G4double t1, G4double sA, G4double sB,
                          G4double tp) {
        const G4double cw[4] = {double(side), double(side), double(side), double(side)};
        const G4double tt[4] = {t0, t1, t1, t0};
        return cellOf(sA, sB, cw, cpn, [&](G4double s, G4int i) {
          return grid.WireSideShift(side, p_lo, p_hi, tt[i], s, cpn[i]) +
                 grid.PlaneNodeShift(cP[i], sg[i] * tp, s, cw[i]);
        });
      };
      wall("_wlo", sideSlab(0, Bthick, Bthick + Althick, -ds_conv, 1. + ds_conv, tp_wall));
      wall("_whi", sideSlab(1, Bthick, Bthick + Althick, -ds_conv, 1. + ds_conv, tp_wall));
      coat("_wlo", sideSlab(0, 0., Bthick, 0., 1., tp_coat));
      coat("_whi", sideSlab(1, 0., Bthick, 0., 1., tp_coat));

      // ── Imprint this cassette assembly once per phi sector (+ rear flip) ────────────
      // One assembly per cassette, imprinted once per slot in this endcap's window; the
      // cassette index travels in the volume name (_C), decoded by EventAction.
      //
      // j is the LOCAL imprint ordinal — G4AssemblyVolume::fImprintsCounter is a per-assembly
      // member, so it restarts at 1 for every cassette and knows nothing about the window.
      // i is the ABSOLUTE ring slot and the sector number recorded; EventAction
      // recovers it as imprint - 1 + sector_first.
      for (G4int j = 0; j < sector_count_; ++j) {
        const G4int i = sector_first_ + j;
        const G4double phi_i = config_.phi_start + i * config_.phi_step;
        G4RotationMatrix Rsec;
        Rsec.rotateZ(-phi_i);
        if (side_ == Side::kRear) Rsec.rotateY(180. * deg);

        const G4RotationMatrix Rfull = Rsec * R_sumo_type;
        const G4ThreeVector trans = Rsec * origin;
        G4Transform3D t3(Rfull, trans);
        cassette->MakeImprint(world, t3, 0, false);

        for (G4int S = 0; S < nS; ++S)
          for (G4int W = 0; W < nW; ++W)
            for (G4int side = 0; side < 2; ++side) {
              const G4ThreeVector pos = Rfull * grid.Center(K, S, W, side) + trans;
              records.push_back({det_id_, sumoT, i, K, side, S, W,
                                 pos.x() / mm, pos.y() / mm, pos.z() / mm});
            }
      }
    }
  }

  // Write the SUMO lookup table (appended; both endcaps share the file).
  const char* outform =
      "%11lld  %1d  %1d  %2d  %1d  %1d  %3d  %2d   %9.3f  %9.3f  %9.3f\n";
  SumoLookupTableWriter writer(outform);
  writer.Write(PowtexDetectorIds::kSumoLookupTableFile, records);
}
