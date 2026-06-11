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

#include <algorithm>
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
                             G4int nStrips, G4int nWires)
    : module_(module), moduleN_(moduleN), tag_(tag),
      n_strips_(nStrips), n_wires_(nWires)
{
  cathode_half_ = Althick / 2 + Bthick;
  // Gas outer face along x_c: voxel-centre offset + clamped voxel half-width.
  half_side_ = module_.side_step / 2 + (module_.side_step / 2 - cathode_half_);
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
  const G4double max_side_half = module_.side_step / 2 - cathode_half_;

  const G4VisAttributes* vis0 = new G4VisAttributes(side0_vis);
  const G4VisAttributes* vis1 = new G4VisAttributes(side1_vis);

  logical_.assign(
      n_strips_,
      std::vector<std::vector<G4LogicalVolume*>>(
          n_wires_, std::vector<G4LogicalVolume*>(2, nullptr)));

  for (G4int S = 0; S < n_strips_; ++S) {
    for (G4int a = 0; a < n_wires_; ++a) {
      const G4double pDz = (module_.strip_step - 0.1 * mm) / 2;
      const G4double dy1 = GasHeight(S - 0.5) / 2;
      const G4double dy2 = GasHeight(S + 0.5) / 2;
      
      const G4double dx1 = std::min(StripArc(S - 0.5, a) / 2, max_side_half);
      const G4double dx2 = std::min(StripArc(S + 0.5, a) / 2, max_side_half);
      
      const G4double dy_shift = (a - (n_wires_ - 1) / 2.0) * module_.gas_height_slope;
      const G4double dz_shift = module_.strip_step;
      const G4double pTheta = std::atan2(std::abs(dy_shift), dz_shift);
      const G4double pPhi = (dy_shift >= 0) ? 90.0 * deg : 270.0 * deg;

      for (G4int side = 0; side < 2; ++side) {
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
  const G4double x = (side == 0 ? -1.0 : 1.0) * module_.side_step / 2;
  const G4double y = (a - (n_wires_ - 1) / 2.0) * GasHeight(S);
  const G4double z = (S - (n_strips_ - 1) / 2.0) * module_.strip_step;
  return G4ThreeVector(x, y, z);
}

G4LogicalVolume* SumoVoxelGrid::Logical(G4int S, G4int a, G4int side) const
{
  return logical_[S][a][side];
}
