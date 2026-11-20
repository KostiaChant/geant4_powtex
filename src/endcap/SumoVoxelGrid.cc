//******************************************************************************
// SumoVoxelGrid.cc
//******************************************************************************
#include "endcap/SumoVoxelGrid.hh"

#include "G4GenericTrap.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4TwoVector.hh"
#include "G4VisAttributes.hh"

#include <iomanip>
#include <sstream>

namespace {
// Zero-padded two-digit index for stable volume-name parsing in EventAction.
G4String Pad2(G4int v)
{
  std::ostringstream os;
  os << std::setw(2) << std::setfill('0') << v;
  return os.str();
}
}  // namespace

SumoVoxelGrid::SumoVoxelGrid(const SumoTypeConfig& typeConfig,
                             const std::array<G4ThreeVector, 8>& corners, G4int sumoT,
                             const G4String& tag, G4double Althick, G4double Bthick,
                             G4int nStrips, G4int nWires,
                             G4double cassette_gap, G4double gas_side_margin_inner, G4double gas_conv_gap,
                             G4double gas_wire_margin, G4double gas_strip_margin)
    : type_config_(typeConfig), corners_(corners), sumoT_(sumoT), tag_(tag),
      n_strips_(nStrips), n_wires_(nWires),
      strip_margin_(gas_strip_margin), wire_margin_(gas_wire_margin)
{
  // Normal distances from a p-node surface to the gas face on either side of it: the
  // cathode-facing face sits behind half the Al substrate + its B4C coat; the
  // inter-cassette face behind half the air gap + a full haube wall + its B4C lining.
  // Both are realized as constant translations of the node quad (constant thickness).
  t_gas_cathode_  = Althick / 2 + Bthick + gas_side_margin_inner;
  t_gas_boundary_ = cassette_gap / 2 + Althick + Bthick + gas_conv_gap;

  // ── SUMO type frame from the 8 world corners ───────────────────────────────────────
  // Corner index c = is*4 + iw*2 + ip for (is,iw,ip) = (strip V/H, wire I/A, plane L/R).
  const G4ThreeVector V = (WorldCorner(0) + WorldCorner(1) + WorldCorner(2) + WorldCorner(3)) / 4.;  // strip 0
  const G4ThreeVector H = (WorldCorner(4) + WorldCorner(5) + WorldCorner(6) + WorldCorner(7)) / 4.;  // strip 15
  const G4ThreeVector I = (WorldCorner(0) + WorldCorner(1) + WorldCorner(4) + WorldCorner(5)) / 4.;  // wire 0
  const G4ThreeVector A = (WorldCorner(2) + WorldCorner(3) + WorldCorner(6) + WorldCorner(7)) / 4.;  // wire 15
  const G4ThreeVector L = (WorldCorner(0) + WorldCorner(2) + WorldCorner(4) + WorldCorner(6)) / 4.;  // plane 0
  const G4ThreeVector R = (WorldCorner(1) + WorldCorner(3) + WorldCorner(5) + WorldCorner(7)) / 4.;  // plane n_planes-1

  origin_ = G4ThreeVector();
  for (G4int c = 0; c < 8; ++c) origin_ += WorldCorner(c);
  origin_ /= 8.;

  // z_c = true front-plane normal (the parallel-plane normal), oriented front->back.
  G4ThreeVector z_hat = (WorldCorner(1) - WorldCorner(0)).cross(WorldCorner(2) - WorldCorner(0)).unit();
  if (z_hat.dot(H - V) < 0) z_hat = -z_hat;
  // y_c = wire direction (I->A), orthogonalised against z; x_c = y × z (right-handed).
  const G4ThreeVector w_dir = A - I;
  const G4ThreeVector y_hat = (w_dir - w_dir.dot(z_hat) * z_hat).unit();
  const G4ThreeVector x_hat = y_hat.cross(z_hat).unit();

  R_sumo_type_ = G4RotationMatrix(x_hat, y_hat, z_hat);  // columns = local axes in world
  R_inv_ = R_sumo_type_.inverse();

  d_strip_ = (H - V).dot(z_hat);   // strip span along the normal (plane separation)
  d_wire_  = (A - I).mag();        // wire span (chord)
  d_plane_ = (R - L).mag();        // plane span (chord)

  // Cache the face normal of every p-node surface, oriented toward +p (a surface's
  // fourth corner lies up to ~12 µm off the plane through the other three). All wall
  // faces and gas p-faces are lattice-line offsets off these quads.
  const G4ThreeVector toward_p = LocalCorner(0.5, 0.5, 1.) - LocalCorner(0.5, 0.5, 0.);
  plane_node_normal_.reserve(type_config_.n_planes + 1);
  for (G4int P = 0; P <= type_config_.n_planes; ++P) {
    const G4double p = double(P) / type_config_.n_planes;
    const G4ThreeVector q[4] = {LocalCorner(0, 0, p), LocalCorner(1, 0, p),
                                LocalCorner(1, 1, p), LocalCorner(0, 1, p)};
    plane_node_normal_.push_back(FaceNormal(q, toward_p));
  }
}

G4double SumoVoxelGrid::DParam(G4int axis, G4double dist) const
{
  const G4double D = (axis == 0 ? d_strip_ : axis == 1 ? d_wire_ : d_plane_);
  return dist / D;
}

G4ThreeVector SumoVoxelGrid::LocalCorner(G4double s, G4double w, G4double p) const
{
  // Trilinear interpolation of the 8 world corners, then map into the SUMO type frame.
  // f_s, f_w, f_p are the interpolation weights of the corner (is, iw, ip).
  G4ThreeVector world;
  for (G4int is = 0; is < 2; ++is) {
    const G4double f_s = is ? s : 1 - s;
    for (G4int iw = 0; iw < 2; ++iw) {
      const G4double f_w = iw ? w : 1 - w;
      for (G4int ip = 0; ip < 2; ++ip) {
        const G4double f_p = ip ? p : 1 - p;
        world += f_s * f_w * f_p * WorldCorner(is * 4 + iw * 2 + ip);
      }
    }
  }
  return R_inv_ * (world - origin_);
}

G4ThreeVector SumoVoxelGrid::Center(G4int K, G4int S, G4int W, G4int side) const
{
  const G4int P = 2 * K + side;
  return LocalCorner((S + 0.5) / n_strips_, (W + 0.5) / n_wires_,
                     (P + 0.5) / type_config_.n_planes);
}

G4ThreeVector SumoVoxelGrid::FaceNormal(const G4ThreeVector (&q)[4],
                                        const G4ThreeVector& toward) const
{
  G4ThreeVector normal_vector = (q[2] - q[0]).cross(q[3] - q[1]).unit();
  if (normal_vector.dot(toward) < 0) normal_vector = -normal_vector;
  return normal_vector;
}

G4ThreeVector SumoVoxelGrid::PlaneNodeShift(G4int P, G4double t, G4double s, G4double w) const
{
  // Offset along the point's own lattice p-line (horizontal: z depends only on s),
  // scaled by 1/cosθ (θ = angle between the p-line and the node normal) so that the
  // point moves by t along the node normal. For a slab whose faces are the offsets t1
  // and t2, the distance from each point of one face to the other face, along the
  // local normal at that point, is |t2 − t1| to within 1e-5 relative
  // (docs/thickness_proof.md §5).
  const G4ThreeVector D = LocalCorner(s, w, 1.) - LocalCorner(s, w, 0.);
  return (t / plane_node_normal_[P].dot(D)) * D;
}

G4ThreeVector SumoVoxelGrid::WireSideShift(G4int side, G4double p0, G4double p1, G4double t,
                                           G4double s, G4double p) const
{
  // Normal of the part of the side face between p0 and p1 (one cassette), oriented
  // outward.
  const G4double w_side = side;
  const G4ThreeVector q[4] = {LocalCorner(0, w_side, p0), LocalCorner(1, w_side, p0),
                              LocalCorner(1, w_side, p1), LocalCorner(0, w_side, p1)};
  const G4ThreeVector wire_dir = LocalCorner(0.5, 1., 0.5) - LocalCorner(0.5, 0., 0.5);
  const G4ThreeVector n = FaceNormal(q, side == 0 ? -wire_dir : wire_dir);
  // Outward lattice w-line at (s,p) (horizontal), with the /cosθ scaling.
  G4ThreeVector D = LocalCorner(s, 1., p) - LocalCorner(s, 0., p);
  if (side == 0) D = -D;
  return (t / n.dot(D)) * D;
}

SumoVoxelGrid::Cell SumoVoxelGrid::CellAbout(const G4ThreeVector (&pn)[4],
                                             const G4ThreeVector (&pf)[4],
                                             const G4ThreeVector& center) const
{
  // G4GenericTrap wants each z-face clockwise; reverse the order if this rectangle came
  // out counter-clockwise in the local (x,y) plane.
  G4double area = 0.;
  for (G4int i = 0; i < 4; ++i)
    area += pn[i].x() * pn[(i + 1) % 4].y() - pn[(i + 1) % 4].x() * pn[i].y();
  const G4int idx_cw[4] = {0, 3, 2, 1};
  const G4int idx_id[4] = {0, 1, 2, 3};
  const G4int* ord = (area > 0 ? idx_cw : idx_id);

  Cell cell;
  cell.center = center;
  cell.halfz = (pf[0].z() - pn[0].z()) / 2.;  // both quads at constant local z
  cell.xy.resize(8);
  for (G4int i = 0; i < 4; ++i) {
    const G4int m = ord[i];
    cell.xy[i]     = G4TwoVector(pn[m].x() - center.x(), pn[m].y() - center.y());
    cell.xy[i + 4] = G4TwoVector(pf[m].x() - center.x(), pf[m].y() - center.y());
  }
  return cell;
}

SumoVoxelGrid::Cell SumoVoxelGrid::MakeCell(const G4ThreeVector (&pn)[4],
                                            const G4ThreeVector (&pf)[4]) const
{
  G4ThreeVector centroid;
  for (G4int i = 0; i < 4; ++i) centroid += pn[i] + pf[i];
  return CellAbout(pn, pf, centroid / 8.);
}

void SumoVoxelGrid::Build(G4Material* gas_mat, const G4Colour& side0_vis,
                          const G4Colour& side1_vis)
{
  const G4VisAttributes* vis0 = new G4VisAttributes(side0_vis);
  const G4VisAttributes* vis1 = new G4VisAttributes(side1_vis);

  const G4int n_cassettes = type_config_.cassettes;
  logical_.assign(n_cassettes, std::vector<std::vector<std::vector<G4LogicalVolume*>>>(
                                   n_strips_, std::vector<std::vector<G4LogicalVolume*>>(
                                                  n_wires_, std::vector<G4LogicalVolume*>(2, nullptr))));

  const G4double ds = DParam(0, strip_margin_);
  const G4double dw = DParam(1, wire_margin_);
  const G4int n_planes = type_config_.n_planes;

  for (G4int K = 0; K < n_cassettes; ++K) {
    for (G4int S = 0; S < n_strips_; ++S) {
      for (G4int W = 0; W < n_wires_; ++W) {
        for (G4int side = 0; side < 2; ++side) {
          const G4int P = 2 * K + side;
          // A gas plane spans nodes P..P+1; its cathode node carries the substrate
          // half + coat, its boundary node the haube half-gap + wall + lining. Each
          // p-face is the node quad offset INTO the plane by that stack (+eps), per
          // corner along its own lattice p-line (no leakage out of the (s,w) cell).
          // Strip/wire faces keep the symmetric parameter insets (gas-gas epsilons).
          const G4double t_lo = side == 0 ? t_gas_boundary_ : t_gas_cathode_;
          const G4double t_hi = side == 0 ? t_gas_cathode_ : t_gas_boundary_;
          const G4double s0 = double(S) / n_strips_ + ds;
          const G4double s1 = double(S + 1) / n_strips_ - ds;
          const G4double w0 = double(W) / n_wires_ + dw;
          const G4double w1 = double(W + 1) / n_wires_ - dw;
          const G4double p_lo = double(P) / n_planes, p_hi = double(P + 1) / n_planes;
          // Lateral corners, cyclic: (w0,lo), (w1,lo), (w1,hi), (w0,hi).
          const G4double cw[4] = {w0, w1, w1, w0};
          const G4double cp[4] = {p_lo, p_lo, p_hi, p_hi};
          G4ThreeVector pn[4], pf[4];
          for (G4int i = 0; i < 4; ++i) {
            const G4int Pn = (i < 2) ? P : P + 1;
            const G4double tt = (i < 2) ? t_lo : -t_hi;
            pn[i] = LocalCorner(s0, cw[i], cp[i]) + PlaneNodeShift(Pn, tt, s0, cw[i]);
            pf[i] = LocalCorner(s1, cw[i], cp[i]) + PlaneNodeShift(Pn, tt, s1, cw[i]);
          }
          const Cell cell = CellAbout(pn, pf, Center(K, S, W, side));

          const G4String name = "GasLayer_" + tag_ + "_T" + std::to_string(sumoT_) +
                                "_K" + Pad2(K) + "_S" + Pad2(S) + "_W" + Pad2(W) + "_C" +
                                std::to_string(side);
          G4GenericTrap* solid = new G4GenericTrap(name, cell.halfz, cell.xy);
          G4LogicalVolume* lv = new G4LogicalVolume(solid, gas_mat, name);
          lv->SetVisAttributes(side == 0 ? vis0 : vis1);
          logical_[K][S][W][side] = lv;
        }
      }
    }
  }
}

G4LogicalVolume* SumoVoxelGrid::Logical(G4int K, G4int S, G4int W, G4int side) const
{
  return logical_[K][S][W][side];
}
