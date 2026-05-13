//******************************************************************************
// JalousieVoxelGrid.cc
//******************************************************************************
#include "JalousieVoxelGrid.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4RotationMatrix.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Trap.hh"
#include "G4VisAttributes.hh"

#include <cmath>

JalousieVoxelGrid::JalousieVoxelGrid(G4int strip_count_half, G4int wire_count)
    : strip_count_half_(strip_count_half), wire_count_(wire_count)
{
  logicTrdGLtopleft.assign(strip_count_half_ + 1,
                           std::vector<G4LogicalVolume*>(wire_count_ + 1, nullptr));
  logicTrdGLbottomleft.assign(strip_count_half_ + 1,
                              std::vector<G4LogicalVolume*>(wire_count_ + 1, nullptr));
  logicTrdGLbottomright.assign(strip_count_half_ + 1,
                               std::vector<G4LogicalVolume*>(wire_count_ + 1, nullptr));
  logicTrdGLtopright.assign(strip_count_half_ + 1,
                            std::vector<G4LogicalVolume*>(wire_count_ + 1, nullptr));

  GLx1.assign(strip_count_half_ + 1,
              std::vector<G4double>(wire_count_ + 1, 0.));
  GLx2.assign(strip_count_half_ + 1,
              std::vector<G4double>(wire_count_ + 1, 0.));
  GLy1.assign(strip_count_half_ + 1,
              std::vector<G4double>(wire_count_ + 1, 0.));
  GLy2.assign(strip_count_half_ + 1,
              std::vector<G4double>(wire_count_ + 1, 0.));
  GLz.assign(strip_count_half_ + 1,
             std::vector<G4double>(wire_count_ + 1, 0.));
}

void JalousieVoxelGrid::Build(G4double dist_det,
                              G4double dtheta,
                              G4double xx1,
                              G4double ixx,
                              G4double izz,
                              G4RotationMatrix* rotTa,
                              const G4ThreeVector& cut_top,
                              const G4ThreeVector& cut_bottom,
                              G4double Gz,
                              G4double Gx1,
                              G4Material* gas_mat,
                              const G4Colour& top_left_vis,
                              const G4Colour& bottom_left_vis,
                              const G4Colour& top_right_vis,
                              const G4Colour& bottom_right_vis)
{
  // Cutter solid used to split top/bottom gas trapezoids around the cathode.
  G4Box* cutBox = new G4Box("Cut", Gz + 1 * cm, Gx1, 10 * cm);

  for (G4int i = 1; i <= strip_count_half_; i++) {
    for (G4int j = 1; j <= wire_count_; j++) {
      GLz[i][j] = izz / 2;
      GLy1[i][j] = xx1 + (j - 1) * ixx;
      GLy2[i][j] = xx1 + j * ixx;
      GLx1[i][j] = (dist_det + (j - 1) * izz) * (tan(i * dtheta) - tan((i - 1) * dtheta));
      GLx2[i][j] = (dist_det + j * izz) * (tan(i * dtheta) - tan((i - 1) * dtheta));

      G4Trap* trdGLleft = new G4Trap(
          "Gas Layers",
          GLz[i][j],
          -i * dtheta,
          0.,
          GLy1[i][j],
          GLx1[i][j] / 2,
          GLx1[i][j] / 2,
          0.,
          GLy2[i][j],
          GLx2[i][j] / 2,
          GLx2[i][j] / 2,
          0.);

      G4Trap* trdGLright = new G4Trap(
          "Gas Layers",
          GLz[i][j],
          i * dtheta,
          0.,
          GLy1[i][j],
          GLx1[i][j] / 2,
          GLx1[i][j] / 2,
          0.,
          GLy2[i][j],
          GLx2[i][j] / 2,
          GLx2[i][j] / 2,
          0.);

      G4VSolid* layerTopLeft =
          new G4SubtractionSolid("LayerTopLeft", trdGLleft, cutBox, rotTa, cut_top);
      G4VSolid* layerTopRight =
          new G4SubtractionSolid("LayerTopRight", trdGLright, cutBox, rotTa, cut_top);
      G4VSolid* layerBottomLeft =
          new G4SubtractionSolid("LayerBottomLeft", trdGLleft, cutBox, rotTa, cut_bottom);
      G4VSolid* layerBottomRight =
          new G4SubtractionSolid("LayerBottomRight", trdGLright, cutBox, rotTa, cut_bottom);

      logicTrdGLtopleft[i][j] = new G4LogicalVolume(layerTopLeft, gas_mat, "GasLayer_TL_M");
      logicTrdGLbottomleft[i][j] = new G4LogicalVolume(layerBottomLeft, gas_mat, "GasLayer_BL_M");
      logicTrdGLtopright[i][j] = new G4LogicalVolume(layerTopRight, gas_mat, "GasLayer_TR_M");
      logicTrdGLbottomright[i][j] = new G4LogicalVolume(layerBottomRight, gas_mat, "GasLayer_BR_M");

      // After the 90-deg segment rotation, top maps to "left" and bottom to "right".
      logicTrdGLtopleft[i][j]->SetVisAttributes(top_left_vis);
      logicTrdGLbottomleft[i][j]->SetVisAttributes(bottom_left_vis);
      logicTrdGLtopright[i][j]->SetVisAttributes(top_right_vis);
      logicTrdGLbottomright[i][j]->SetVisAttributes(bottom_right_vis);
    }
  }
}

G4int JalousieVoxelGrid::StripCountHalf() const
{
  return strip_count_half_;
}

G4int JalousieVoxelGrid::WireCount() const
{
  return wire_count_;
}
