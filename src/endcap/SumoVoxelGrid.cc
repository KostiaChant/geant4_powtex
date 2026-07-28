//******************************************************************************
// SumoVoxelGrid.cc
//******************************************************************************
#include "endcap/SumoVoxelGrid.hh"

#include "G4GenericTrap.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4SystemOfUnits.hh"
#include "G4TwoVector.hh"
#include "G4VisAttributes.hh"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace {
// Zero-padded two-digit index for stable volume-name parsing in SteppingAction.
G4String Pad2(G4int v)
{
  std::ostringstream os;
  os << std::setw(2) << std::setfill('0') << v;
  return os.str();
}
}  // namespace

SumoVoxelGrid::SumoVoxelGrid(const SumoModuleConfig& module, G4int moduleN,
                             const G4String& tag, G4double Althick, G4double Bthick,
                             G4int nStrips, G4int nWires,
                             G4double gas_side_margin_inner, G4double gas_conv_gap,
                             G4double gas_wire_margin, G4double gas_strip_margin)
    : module_(module), moduleN_(moduleN), tag_(tag),
      n_strips_(nStrips), n_wires_(nWires),
      strip_margin_(gas_strip_margin), wire_margin_(gas_wire_margin)
{
  // Normal distances from a w-node surface to the gas face on either side of it: the
  // cathode-facing face sits behind half the Al substrate + its B4C coat; the
  // inter-cassette face behind half the air gap + a full haube wall + its B4C lining.
  // Both are realized as constant translations of the node quad (constant thickness).
  t_gas_cathode_  = Althick / 2 + Bthick + gas_side_margin_inner;
  t_gas_boundary_ = module_.cassette_gap / 2 + Althick + Bthick + gas_conv_gap;

  // ── Module-local frame from the 8 world corners ────────────────────────────────────
  // Corner index c = i*4 + j*2 + k for (i,j,k) = (strip V/H, wire I/A, plane L/R).
  const G4ThreeVector V = (CornerMm(0) + CornerMm(1) + CornerMm(2) + CornerMm(3)) / 4.;  // strip 0
  const G4ThreeVector H = (CornerMm(4) + CornerMm(5) + CornerMm(6) + CornerMm(7)) / 4.;  // strip 15
  const G4ThreeVector I = (CornerMm(0) + CornerMm(1) + CornerMm(4) + CornerMm(5)) / 4.;  // wire 0
  const G4ThreeVector A = (CornerMm(2) + CornerMm(3) + CornerMm(6) + CornerMm(7)) / 4.;  // wire 15
  const G4ThreeVector L = (CornerMm(0) + CornerMm(2) + CornerMm(4) + CornerMm(6)) / 4.;  // plane 0
  const G4ThreeVector R = (CornerMm(1) + CornerMm(3) + CornerMm(5) + CornerMm(7)) / 4.;  // plane Nc-1

  origin_ = G4ThreeVector();
  for (G4int c = 0; c < 8; ++c) origin_ += CornerMm(c);
  origin_ /= 8.;

  // z_c = true front-plane normal (the parallel-plane normal), oriented front->back.
  G4ThreeVector z_hat = (CornerMm(1) - CornerMm(0)).cross(CornerMm(2) - CornerMm(0)).unit();
  if (z_hat.dot(H - V) < 0) z_hat = -z_hat;
  // y_c = wire direction (I->A), orthogonalised against z; x_c = y × z (right-handed).
  const G4ThreeVector w_dir = A - I;
  const G4ThreeVector y_hat = (w_dir - w_dir.dot(z_hat) * z_hat).unit();
  const G4ThreeVector x_hat = y_hat.cross(z_hat).unit();

  R_mod_ = G4RotationMatrix(x_hat, y_hat, z_hat);  // columns = local axes in world
  R_inv_ = R_mod_.inverse();

  d_strip_ = (H - V).dot(z_hat);   // strip span along the normal (plane separation)
  d_wire_  = (A - I).mag();        // wire span (chord)
  d_plane_ = (R - L).mag();        // plane span (chord)

  // Every strip cell has the same local-z depth (depth is linear in u, v/w-independent).
  gas_half_z_ = d_strip_ / (2. * n_strips_) - strip_margin_;

  // Cache the face normal of every w-node surface (planar to ≤0.1 mm), oriented
  // toward +w. All wall faces and gas w-faces are lattice-line offsets off these quads.
  const G4ThreeVector toward_w = LocalCorner(0.5, 0.5, 1.) - LocalCorner(0.5, 0.5, 0.);
  w_node_n_.reserve(module_.n_planes + 1);
  for (G4int e = 0; e <= module_.n_planes; ++e) {
    const G4double w = double(e) / module_.n_planes;
    const G4ThreeVector q[4] = {LocalCorner(0, 0, w), LocalCorner(1, 0, w),
                                LocalCorner(1, 1, w), LocalCorner(0, 1, w)};
    w_node_n_.push_back(FaceNormal(q, toward_w));
  }
}

G4ThreeVector SumoVoxelGrid::CornerMm(G4int c) const
{
  return G4ThreeVector(module_.corners[c][0] * mm, module_.corners[c][1] * mm,
                       module_.corners[c][2] * mm);
}

G4double SumoVoxelGrid::DParam(G4int axis, G4double dist) const
{
  const G4double D = (axis == 0 ? d_strip_ : axis == 1 ? d_wire_ : d_plane_);
  return dist / D;
}

G4ThreeVector SumoVoxelGrid::LocalCorner(G4double u, G4double v, G4double w) const
{
  // Trilinear interpolation of the 8 world corners, then map into the module-local frame.
  G4ThreeVector world;
  for (G4int i = 0; i < 2; ++i) {
    const G4double wu = i ? u : 1 - u;
    for (G4int j = 0; j < 2; ++j) {
      const G4double wv = j ? v : 1 - v;
      for (G4int k = 0; k < 2; ++k) {
        const G4double ww = k ? w : 1 - w;
        world += wu * wv * ww * CornerMm(i * 4 + j * 2 + k);
      }
    }
  }
  return R_inv_ * (world - origin_);
}

G4ThreeVector SumoVoxelGrid::Center(G4int k, G4int S, G4int a, G4int side) const
{
  const G4int e = 2 * k + side;
  return LocalCorner((S + 0.5) / n_strips_, (a + 0.5) / n_wires_,
                     (e + 0.5) / module_.n_planes);
}

G4ThreeVector SumoVoxelGrid::FaceNormal(const G4ThreeVector (&q)[4],
                                        const G4ThreeVector& toward) const
{
  G4ThreeVector normal_vector = (q[2] - q[0]).cross(q[3] - q[1]).unit();
  if (normal_vector.dot(toward) < 0) normal_vector = -normal_vector;
  return normal_vector;
}

G4ThreeVector SumoVoxelGrid::WNodeShift(G4int e, G4double t, G4double u, G4double v) const
{
  // Offset along the point's own lattice w-line (horizontal: z depends only on u),
  // scaled so the NORMAL travel is exactly t (the per-corner /cosθ correction). Node
  // quads are planar, so all shifted corners land exactly on the parallel plane.
  const G4ThreeVector D = LocalCorner(u, v, 1.) - LocalCorner(u, v, 0.);
  return (t / w_node_n_[e].dot(D)) * D;
}

G4ThreeVector SumoVoxelGrid::VSideShift(G4int side, G4double w0, G4double w1, G4double t,
                                        G4double u, G4double w) const
{
  // Band-restricted face normal (the full side face is twisted; per band the
  // residual normal spread is negligible), oriented outward.
  const G4double vv = side;
  const G4ThreeVector q[4] = {LocalCorner(0, vv, w0), LocalCorner(1, vv, w0),
                              LocalCorner(1, vv, w1), LocalCorner(0, vv, w1)};
  const G4ThreeVector a_dir = LocalCorner(0.5, 1., 0.5) - LocalCorner(0.5, 0., 0.5);
  const G4ThreeVector n = FaceNormal(q, side == 0 ? -a_dir : a_dir);
  // Outward lattice v-line at (u,w) (horizontal), with the /cosθ scaling.
  G4ThreeVector D = LocalCorner(u, 1., w) - LocalCorner(u, 0., w);
  if (side == 0) D = -D;
  return (t / n.dot(D)) * D;
}

G4double SumoVoxelGrid::WParamInset(G4int e, G4double t) const
{
  // Minimum plane-normal chord n̂·(dP/dw) over the four face corners; the chord is
  // bilinear in (u,v), so its extrema sit at the corners.
  G4double g_min = DBL_MAX;
  for (G4int i = 0; i < 2; ++i)
    for (G4int j = 0; j < 2; ++j)
      g_min = std::min(g_min, w_node_n_[e].dot(LocalCorner(i, j, 1) - LocalCorner(i, j, 0)));
  return (t + 0.005 * mm) / g_min;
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

  const G4int cass = module_.cassettes;
  logical_.assign(cass, std::vector<std::vector<std::vector<G4LogicalVolume*>>>(
                            n_strips_, std::vector<std::vector<G4LogicalVolume*>>(
                                           n_wires_, std::vector<G4LogicalVolume*>(2, nullptr))));

  const G4double du = DParam(0, strip_margin_);
  const G4double dv = DParam(1, wire_margin_);
  const G4int Np = module_.n_planes;

  for (G4int k = 0; k < cass; ++k) {
    for (G4int S = 0; S < n_strips_; ++S) {
      for (G4int a = 0; a < n_wires_; ++a) {
        for (G4int side = 0; side < 2; ++side) {
          const G4int e = 2 * k + side;
          // A gas plane spans nodes e..e+1; its cathode node carries the substrate
          // half + coat, its boundary node the haube half-gap + wall + lining. Each
          // w-face is the node quad offset INTO the plane by that stack (+eps), per
          // corner along its own lattice w-line (no leakage out of the (u,v) cell).
          // Strip/wire faces keep the symmetric parameter insets (gas-gas epsilons).
          const G4double t_lo = side == 0 ? t_gas_boundary_ : t_gas_cathode_;
          const G4double t_hi = side == 0 ? t_gas_cathode_ : t_gas_boundary_;
          const G4double u0 = double(S) / n_strips_ + du;
          const G4double u1 = double(S + 1) / n_strips_ - du;
          const G4double v0 = double(a) / n_wires_ + dv;
          const G4double v1 = double(a + 1) / n_wires_ - dv;
          const G4double w_lo = double(e) / Np, w_hi = double(e + 1) / Np;
          // Lateral corners, cyclic: (v0,lo), (v1,lo), (v1,hi), (v0,hi).
          const G4double cv[4] = {v0, v1, v1, v0};
          const G4double cw[4] = {w_lo, w_lo, w_hi, w_hi};
          G4ThreeVector pn[4], pf[4];
          for (G4int i = 0; i < 4; ++i) {
            const G4int en = (i < 2) ? e : e + 1;
            const G4double tt = (i < 2) ? t_lo : -t_hi;
            pn[i] = LocalCorner(u0, cv[i], cw[i]) + WNodeShift(en, tt, u0, cv[i]);
            pf[i] = LocalCorner(u1, cv[i], cw[i]) + WNodeShift(en, tt, u1, cv[i]);
          }
          const Cell cell = CellAbout(pn, pf, Center(k, S, a, side));

          const G4String name = "GasLayer_" + tag_ + "_M" + std::to_string(moduleN_) +
                                "_K" + Pad2(k) + "_S" + Pad2(S) + "_W" + Pad2(a) + "_C" +
                                std::to_string(side);
          G4GenericTrap* solid = new G4GenericTrap(name, cell.halfz, cell.xy);
          G4LogicalVolume* lv = new G4LogicalVolume(solid, gas_mat, name);
          lv->SetVisAttributes(side == 0 ? vis0 : vis1);
          logical_[k][S][a][side] = lv;
        }
      }
    }
  }
}

G4LogicalVolume* SumoVoxelGrid::Logical(G4int k, G4int S, G4int a, G4int side) const
{
  return logical_[k][S][a][side];
}
