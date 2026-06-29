//******************************************************************************
// SumoVoxelGrid.cc
//******************************************************************************
#include "endcap/SumoVoxelGrid.hh"

#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4SystemOfUnits.hh"
#include "G4Trap.hh"
#include "G4VisAttributes.hh"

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
                             G4double gas_side_margin_outer,
                             G4double gas_side_margin_inner, G4double gas_wire_margin)
    : module_(module), moduleN_(moduleN), tag_(tag),
      n_strips_(nStrips), n_wires_(nWires),
      gas_side_margin_outer_(gas_side_margin_outer),
      gas_side_margin_inner_(gas_side_margin_inner),
      gas_wire_margin_(gas_wire_margin)
{
  cathode_half_ = Althick / 2 + Bthick;
}

G4double SumoVoxelGrid::GasHeight(G4double S) const
{
  // Wire-direction voxel extent grows linearly with strip index.
  return module_.gas_height_0 + module_.gas_height_slope * S;
}

G4double SumoVoxelGrid::StripArc(G4double S, G4double a) const
{
  // Side-direction voxel extent (bilinear in strip and wire indices).
  return module_.arc_b0 + module_.arc_bS * S + module_.arc_ba * a +
         module_.arc_bSa * S * a;
}

void SumoVoxelGrid::Build(G4Material* gas_mat,
                          const G4Colour& side0_vis,
                          const G4Colour& side1_vis)
{
  const G4VisAttributes* vis0 = new G4VisAttributes(side0_vis);
  const G4VisAttributes* vis1 = new G4VisAttributes(side1_vis);

  logical_.assign(
      n_strips_,
      std::vector<std::vector<G4LogicalVolume*>>(
          n_wires_, std::vector<G4LogicalVolume*>(2, nullptr)));

  const G4double pDz = (module_.strip_step - 0.1 * mm) / 2;  // loop-invariant

  for (G4int S = 0; S < n_strips_; ++S) {
    for (G4int a = 0; a < n_wires_; ++a) {
      const G4double dy1 = GasHeight(S - 0.5) / 2 - gas_wire_margin_;
      const G4double dy2 = GasHeight(S + 0.5) / 2 - gas_wire_margin_;

      // Asymmetric side carve from the gas face-x single source of truth (header):
      // inner (cathode) face pinned flat at InnerFaceX(); outer (neighbour) face at
      // GasOuterFaceX(). Half-widths grow with the strip face (dx2 > dx1 since the arc
      // increases with S).
      const G4double dx1 = HalfWidthAt(S - 0.5, a);
      const G4double dx2 = HalfWidthAt(S + 0.5, a);

      // Wire-direction (y) face-centre shift: the existing per-voxel taper of the fan.
      const G4double dy_shift = (a - (n_wires_ - 1) / 2.0) * module_.gas_height_slope;
      const G4double dz_shift = module_.strip_step;

      for (G4int side = 0; side < 2; ++side) {
        // Side-direction (x) face-centre shift that pins the INNER (cathode-facing)
        // gas face flat for every z. The half-width grows from dx1 to dx2 along z while
        // FaceCentreX() moves by the same amount, so shifting the +z face centre by the
        // centre movement keeps the inner face fixed and both outer faces where they
        // were (haube clearance unchanged). Deriving shift_x from FaceCentreX() keeps
        // this flat-inner invariant even if StripArc(S,a) ever becomes nonlinear.
        // Reduces to the pure y-taper (old pPhi = ±90°) when the centre does not move.
        // Cancellation is approximate to ~sub-µm: the tilt uses dz_shift = strip_step
        // while the trap z extent is 2*pDz = strip_step-0.1mm, leaving a residual ≪ the
        // 10 µm inner clearance (consistent with the pre-existing y-taper).
        const G4double shift_x =
            (side == 0 ? -1.0 : 1.0) * (FaceCentreX(S + 0.5, a) - FaceCentreX(S - 0.5, a));
        const G4double pTheta = std::atan(std::hypot(shift_x, dy_shift) / dz_shift);
        const G4double pPhi = std::atan2(dy_shift, shift_x);

        const G4String name = "GasLayer_" + tag_ + "_M" + std::to_string(moduleN_) +
                              "_S" + Pad2(S) + "_W" + Pad2(a) + "_C" + std::to_string(side);
        G4Trap* trap = new G4Trap(name, pDz, pTheta, pPhi, dy1, dx1, dx1, 0., dy2, dx2, dx2, 0.);
        G4LogicalVolume* lv = new G4LogicalVolume(trap, gas_mat, name);
        lv->SetVisAttributes(side == 0 ? vis0 : vis1);
        logical_[S][a][side] = lv;
      }
    }
  }
}

G4ThreeVector SumoVoxelGrid::Center(G4double S, G4double a, G4int side) const
{
  // Centroid x = midpoint of the inner and outer gas faces (the same face-x source of
  // truth Build() uses), so the centre and the trap half-widths cannot drift apart.
  const G4double x = (side == 0 ? -1.0 : 1.0) * FaceCentreX(S, a);
  const G4double y = (a - (n_wires_ - 1) / 2.0) * GasHeight(S);
  const G4double z = (S - (n_strips_ - 1) / 2.0) * module_.strip_step;
  return G4ThreeVector(x, y, z);
}

G4LogicalVolume* SumoVoxelGrid::Logical(G4int S, G4int a, G4int side) const
{
  return logical_[S][a][side];
}
