//******************************************************************************
// MantleVoxelGrid.cc
//******************************************************************************
#include "mantle/MantleVoxelGrid.hh"

#include "PowtexShared.hh"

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
#include <cstdio>

namespace
{
// Gas voxel name GasLayer_MA_S<sss>_W<ww>_P<p>: segment strip and wire (both 0-based) and
// the gas section: P1 on the +y side of the cathode in the segment frame (top), P0 on -y (bottom).
G4String GasVoxelName(G4int strip, G4int wire, G4int side)
{
  char name[48];
  std::snprintf(name, sizeof(name), "GasLayer_%s_S%03d_W%02d_P%d",
                PowtexDetectorIds::kMantleTag, strip, wire, side);
  return name;
}
}  // namespace

MantleVoxelGrid::MantleVoxelGrid(G4int strip_count_half, G4int wire_count)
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
  centreHeight.assign(strip_count_half_ + 1,
                      std::vector<G4double>(wire_count_ + 1, 0.));
}

void MantleVoxelGrid::Build(G4double wireStackDistance,
                            G4double dtheta,
                            G4double gasTrapHalfThicknessInner,
                            G4double gasTrapHalfThicknessStep,
                            G4double wireLayerDepth,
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
      GLz[i][j] = wireLayerDepth / 2;
      GLy1[i][j] = gasTrapHalfThicknessInner + (j - 1) * gasTrapHalfThicknessStep;
      GLy2[i][j] = gasTrapHalfThicknessInner + j * gasTrapHalfThicknessStep;

      // Seen from the sample, half-strip i covers the angles (i-1)*dtheta to i*dtheta from the
      // segment's middle plane. At distance D from the sample (along the depth) its edges lie at
      // heights D*tanLow and D*tanHigh, so both side faces of the voxel lie in planes through the
      // sample, and neighbouring strips share a face. GLx1 and GLx2 are the voxel's widths at the
      // front (D = frontDistance) and the back of its wire layer; its centre line, through the
      // middle of both faces, rises at tanTilt per unit depth.
      const G4double tanLow = tan((i - 1) * dtheta);
      const G4double tanHigh = tan(i * dtheta);
      const G4double tanTilt = (tanLow + tanHigh) / 2;
      const G4double tilt = atan(tanTilt);
      const G4double frontDistance = wireStackDistance + (j - 1) * wireLayerDepth;
      GLx1[i][j] = frontDistance * (tanHigh - tanLow);
      GLx2[i][j] = (frontDistance + wireLayerDepth) * (tanHigh - tanLow);
      centreHeight[i][j] = (frontDistance + wireLayerDepth / 2) * tanTilt;

      G4Trap* trdGLleft = new G4Trap(
          "Gas Layers",
          GLz[i][j],
          -tilt,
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
          tilt,
          0.,
          GLy1[i][j],
          GLx1[i][j] / 2,
          GLx1[i][j] / 2,
          0.,
          GLy2[i][j],
          GLx2[i][j] / 2,
          GLx2[i][j] / 2,
          0.);

      const G4String nameTopLeft = GasVoxelName(LeftStrip(i), j - 1, 1);
      const G4String nameTopRight = GasVoxelName(RightStrip(i), j - 1, 1);
      const G4String nameBottomLeft = GasVoxelName(LeftStrip(i), j - 1, 0);
      const G4String nameBottomRight = GasVoxelName(RightStrip(i), j - 1, 0);

      G4VSolid* layerTopLeft =
          new G4SubtractionSolid(nameTopLeft, trdGLleft, cutBox, rotTa, cut_top);
      G4VSolid* layerTopRight =
          new G4SubtractionSolid(nameTopRight, trdGLright, cutBox, rotTa, cut_top);
      G4VSolid* layerBottomLeft =
          new G4SubtractionSolid(nameBottomLeft, trdGLleft, cutBox, rotTa, cut_bottom);
      G4VSolid* layerBottomRight =
          new G4SubtractionSolid(nameBottomRight, trdGLright, cutBox, rotTa, cut_bottom);

      logicTrdGLtopleft[i][j] = new G4LogicalVolume(layerTopLeft, gas_mat, nameTopLeft);
      logicTrdGLbottomleft[i][j] = new G4LogicalVolume(layerBottomLeft, gas_mat, nameBottomLeft);
      logicTrdGLtopright[i][j] = new G4LogicalVolume(layerTopRight, gas_mat, nameTopRight);
      logicTrdGLbottomright[i][j] =
          new G4LogicalVolume(layerBottomRight, gas_mat, nameBottomRight);

      // After the 90-deg segment rotation, top maps to "left" and bottom to "right".
      logicTrdGLtopleft[i][j]->SetVisAttributes(top_left_vis);
      logicTrdGLbottomleft[i][j]->SetVisAttributes(bottom_left_vis);
      logicTrdGLtopright[i][j]->SetVisAttributes(top_right_vis);
      logicTrdGLbottomright[i][j]->SetVisAttributes(bottom_right_vis);
    }
  }
}

G4int MantleVoxelGrid::StripCountHalf() const
{
  return strip_count_half_;
}

G4int MantleVoxelGrid::WireCount() const
{
  return wire_count_;
}
