//******************************************************************************
// MantleDetectorBuilder.cc
//******************************************************************************
#include "mantle/MantleDetectorBuilder.hh"

#include "mantle/MantleVoxelGrid.hh"
#include "LookupTableWriter.hh"

#include "G4AssemblyVolume.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4Exception.hh"
#include "G4LogicalVolume.hh"
#include "G4RotationMatrix.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4Trd.hh"
#include "G4Trap.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

#include <cmath>
#include <memory>
#include <vector>

MantleDetectorBuilder::MantleDetectorBuilder(const MantleConfig& config,
                                             const PowtexMaterialsCatalog& materials,
                                             const MantleVisualization& vis)
    : config_(config), materials_(materials), vis_(vis),
      module_first_(config.module_first), module_count_(config.module_count)
{
  if (module_count_ == 0) module_count_ = config_.no_modulesM;  // 0 = all (see MantleConfig)

  if (!WindowFitsRing(module_first_, module_count_, config_.no_modulesM)) {
    G4ExceptionDescription msg;
    msg << "Mantle module window [" << module_first_ << ", "
        << module_first_ + module_count_ << ") does not fit the " << config_.no_modulesM
        << "-module ring. Check MantleConfig::module_first/module_count in "
        << "DetectorConfig.hh.";
    G4Exception("MantleDetectorBuilder::MantleDetectorBuilder", "Powtex_Mantle001",
                FatalException, msg);
  }
}

void MantleDetectorBuilder::Construct(G4LogicalVolume* world)
{
  G4cout << "   " << G4endl;
  G4cout << " *******The Powtex Mantle detector*******" << G4endl;
  G4cout << "   " << G4endl;
  G4cout << "   " << G4endl;

  // Outer Al haube trapezoid half-dimensions.
  G4double Aly1 = 1719.2 / 2 * mm;
  G4double Aly2 = 2316. / 2 * mm;
  G4double Alz = 255. / 2 * mm;
  G4double Alx1 = 15.2 / 2 * mm;
  G4double Alx2 = 22.8 / 2 * mm;

  // Taper angles of the segment walls.
  G4double theta_y = atan((Aly2 - Aly1) / 2 / Alz); // angle in rad
  G4double theta_x = atan((Alx2 - Alx1) / 2 / Alz); // angle in rad

  G4cout << "angle wings segment theta_y [deg]= " << theta_y * 180 / M_PI << G4endl;
  G4cout << "angle tapering segment theta_x [deg]= " << theta_x * 180 / M_PI << G4endl;

  // Derived dimensions for B coating and active gas volume.
  G4double By1 = Aly1 - config_.Althick / cos(theta_y);
  G4double Bz = Alz - config_.Althick;
  G4double Bx1 = Alx1 - config_.Althick / cos(theta_x);

  G4double By2 = Aly2 - config_.Althick / cos(theta_y);
  G4double Bx2 = Alx2 - config_.Althick / cos(theta_x);

  G4double Gz = Bz - config_.Bthick;

  G4double Gy1 = By1 - config_.Bthick / cos(theta_y);
  G4double Gx1 = Bx1 - config_.Bthick / cos(theta_x);

  G4double Gy2 = By2 - config_.Bthick / cos(theta_y);
  G4double Gx2 = Bx2 - config_.Bthick / cos(theta_x);

  // Geometry diagnostics printed at startup for quick sanity checks.
  G4cout << "tan(dthetaM) [rad] = " << tan(config_.dthetaM) << G4endl;
  G4cout << "sin(theta_x) [rad] = " << sin(theta_x) << G4endl;
  G4cout << "tan(theta_x) [rad] = " << tan(theta_x) << G4endl;
  G4cout << " " << G4endl;

  G4cout << "(neutron path through Al Haube for tilt_theta = 0 deg): Althick/sin(theta_x) [mm] = "
         << config_.Althick / sin(theta_x) << G4endl;
  G4cout << "Althick/cos(theta_x) [mm] = " << config_.Althick / cos(theta_x) << G4endl;
  G4cout << " " << G4endl;
  G4cout << "(neutron path through Al Cathode): Althick/sin(tilt_theta) [mm] = "
         << config_.Althick / sin(config_.tilt_theta * deg) << G4endl;
  G4cout << "Althick/cos(tilt_theta) [mm] = "
         << config_.Althick / cos(config_.tilt_theta * deg) << G4endl;
  G4cout << " " << G4endl;
  G4cout << "(neutron path through Al Haube: Althick/sin(theta_x+tilt_theta) [mm] = "
         << config_.Althick / sin(theta_x + config_.tilt_theta * deg) << G4endl;
  G4cout << "Althick/cos(theta_x+tilt_theta) [mm] = "
         << config_.Althick / cos(theta_x + config_.tilt_theta * deg) << G4endl;
  G4cout << " " << G4endl;

  G4cout << "(neutron path through B Haube at tilt_theta = 0 deg): Bthick/sin(theta_x) [mm] = "
         << config_.Bthick / sin(theta_x) << G4endl;
  G4cout << "Bthick/cos(theta_x) [mm] = " << config_.Bthick / cos(theta_x) << G4endl;
  G4cout << " " << G4endl;
  G4cout << "Bthick/cos(theta_x + tilt_theta) [mm] = "
         << config_.Bthick / cos(theta_x + config_.tilt_theta * deg) << G4endl;
  G4cout << "(neutron path through B Haube): Bthick/sin(theta_x + tilt_theta) [mm] = "
         << config_.Bthick / sin(theta_x + config_.tilt_theta * deg) << G4endl;
  G4cout << " " << G4endl;
  G4cout << "Bthick/cos(tilt_theta) [mm] = "
         << config_.Bthick / cos(config_.tilt_theta * deg) << G4endl;
  G4cout << "(neutron path through B Cathode): Bthick/sin(angle) [mm] = "
         << config_.Bthick / sin(config_.tilt_theta * deg) << G4endl;
  G4cout << " " << G4endl;

  G4cout << "Gx1 [mm] = " << Gx1 << G4endl;
  G4cout << "Gx2 [mm] = " << Gx2 << G4endl;
  G4cout << "Gy1 [mm] = " << Gy1 << G4endl;
  G4cout << "Gy2 [mm] = " << Gy2 << G4endl;
  G4cout << "Gz [mm] = " << Gz << G4endl;
  G4cout << "         " << G4endl;

  // Cathode substrate and coating dimensions. Along the height they end margin short of the
  // outer surface of the haube's B4C lining (see MantleConfig::margin); along the depth they
  // span the gas between the front and back lining, gas_conv_gap short at each end
  G4double CathSubstrY1 = By1 - config_.margin;
  G4double CathSubstrY2 = By2 - config_.margin;
  G4double CathSubstrZ = Gz - config_.gas_conv_gap;

  G4double CathConvY1 = CathSubstrY1;
  G4double CathConvY2 = CathSubstrY2;
  G4double CathConvZ = CathSubstrZ;

  G4double CathSubstrX1 = config_.Althick / 2;
  G4double CathSubstrX2 = config_.Althick / 2;
  G4double CathConvX1 = config_.Bthick / 2;
  G4double CathConvX2 = config_.Bthick / 2;

  // Reused rotations for segment assemblies and gas voxels.
  // Using unique pointer for automatic cleanup after Geant4 clones them during placement.
  auto rotT13 = std::make_unique<G4RotationMatrix>();  // assembly orientation
  auto rotTa = std::make_unique<G4RotationMatrix>();   // subtraction-solid orientation
  auto rotGL = std::make_unique<G4RotationMatrix>();   // gas voxel orientation

  G4ThreeVector T14t, T14b, T14, T14h;
  G4ThreeVector Th, ThC1, ThC2;
  G4ThreeVector TGL, Ts, Tsm;

  // Orient gas voxels so local strip/wire coordinates align with segment frame.
  rotGL->rotateY(90. * deg);
  G4RotationMatrix* rotTa_raw = rotTa.get();  // raw pointer for subtraction solids
  G4RotationMatrix* rotGL_raw = rotGL.get();  // raw pointer for placements

  T14t = G4ThreeVector(0., -Gx1 - CathSubstrX1, 0);
  T14b = G4ThreeVector(0., Gx1 + 2 * CathConvX1 + CathSubstrX1, 0);

  T14 = G4ThreeVector(0., 0., 0.);

  // T14h is for killing the coating on the haube (detector wall)
  T14h = G4ThreeVector(config_.Bthick / cos(theta_x + config_.tilt_theta * deg) / 2, 0., 0.);

  // Gas voxel templates for the Jalousie detector geometry.
  MantleVoxelGrid mantleVoxels(config_.n_stripsM / 2, config_.n_wiresM);

  // Each gas voxel starts as a G4Trap whose half-length across the segment thickness
  // (pDy, stored as GLy) spans both gas sections; the cathode cut in MantleVoxelGrid keeps one
  // gas section. gasTrapHalfThicknessInner is that half-length at the front of wire 0,
  // gasTrapHalfThicknessOuter at the back of the last wire layer, and
  // gasTrapHalfThicknessStep is its growth per wire layer.
  //
  // Along the depth, the wire layers fill the gas between the front and back B4C linings, with
  // gas_conv_gap left at each end, in equal layers of depth wireLayerDepth.
  const G4double wireStackDepth = 2 * Gz - 2 * config_.gas_conv_gap;
  G4double wireLayerDepth = wireStackDepth / config_.n_wiresM;
  // Across the thickness, the -y gas section's outer face lies at Althick + 2*Bthick + GLy
  // from the cathode's mid-plane (the +y gas section's one Bthick closer). The side lining's
  // inner surface lies at Gx1 at the front lining and Gx2 at the back one, linear in between, so
  // GLy follows it, gas_conv_gap short, from one end of the wire stack to the other.
  const G4double liningSlope = (Gx2 - Gx1) / (2 * Gz);  // growth of Gx per unit depth
  G4double gasTrapHalfThicknessInner = Gx1 + liningSlope * config_.gas_conv_gap
                                       - config_.Althick - 2 * config_.Bthick
                                       - config_.gas_conv_gap;
  G4double gasTrapHalfThicknessOuter = Gx2 - liningSlope * config_.gas_conv_gap
                                       - config_.Althick - 2 * config_.Bthick
                                       - config_.gas_conv_gap;
  G4double gasTrapHalfThicknessStep =
      (gasTrapHalfThicknessOuter - gasTrapHalfThicknessInner) / config_.n_wiresM;

  G4cout << "strips " << config_.n_stripsM / 2 - 1 << " and " << config_.n_stripsM / 2
         << " are at the centre of the segment, 0 and " << config_.n_stripsM - 1
         << " at its edges." << G4endl;
  G4cout << "wire 0 is closest to the sample, wire " << config_.n_wiresM - 1
         << " is closest to the shielding." << G4endl;
  G4cout << "   " << G4endl;
  G4cout << "depth of a voxel (wireLayerDepth) is " << wireLayerDepth * mm << G4endl;
  G4cout << "   " << G4endl;

  // Build gas voxels for all strip/wire indices in one segment.
  // dist_det is the distance from the sample to the haube's outer surface at the inner face;
  // the wire stack starts behind the Al wall, its B4C lining and gas_conv_gap.
  mantleVoxels.Build(config_.dist_det + config_.Althick + config_.Bthick + config_.gas_conv_gap,
                     config_.dthetaM,
                     gasTrapHalfThicknessInner,
                     gasTrapHalfThicknessStep,
                     wireLayerDepth,
                     rotTa.get(),
                     T14t,
                     T14b,
                     Gz,
                     Gx1,
                     materials_.Gas(),
                     vis_.gas_top_left,
                     vis_.gas_bottom_left,
                     vis_.gas_top_right,
                     vis_.gas_bottom_right);

  // Trapezoid shells from outside to inside.
  G4VSolid* Trd1 = new G4Trd("Al Box", Alx1, Alx2, Aly1, Aly2, Alz);
  G4VSolid* Trd2 = new G4Trd("B Box", Bx1, Bx2, By1, By2, Bz);
  G4VSolid* Trd3 = new G4Trd("Gas Box", Gx1, Gx2, Gy1, Gy2, Gz);
  // Volume names: <part>_MA[_P<p>], as on the endcaps. P1 is the cathode coat on the +y
  // side of the cathode (facing the top gas section), P0 the one on -y (bottom gas section).
  const G4String tag = G4String("_") + PowtexDetectorIds::kMantleTag;
  const G4String nameHaube = "Haube" + tag;
  const G4String nameHaubeConverter = "Converter Haube" + tag;
  const G4String nameCathodeSubstrate = "Cathode Substrate" + tag;
  const G4String nameCathodeConverterP1 = "Converter Cathode" + tag + "_P1";
  const G4String nameCathodeConverterP0 = "Converter Cathode" + tag + "_P0";
  const G4String nameShielding = "Shielding" + tag;

  G4VSolid* Trd4 = new G4Trd(nameCathodeSubstrate, CathSubstrX1, CathSubstrX2,
                             CathSubstrY1, CathSubstrY2, CathSubstrZ);
  G4VSolid* Trd5 = new G4Trd(nameCathodeConverterP1, CathConvX1, CathConvX2,
                             CathConvY1, CathConvY2, CathConvZ);
  G4VSolid* Trd6 = new G4Trd(nameCathodeConverterP0, CathConvX1, CathConvX2,
                             CathConvY1, CathConvY2, CathConvZ);

  G4VSolid* Bshield = new G4Trd(nameShielding, Alx2, Alx2, Aly2, Aly2, config_.shieldz);

  // Wall coatings from boolean subtraction of nested trapezoids on both detector walls.
  G4VSolid* Trd23 = new G4SubtractionSolid(nameHaubeConverter, Trd2, Trd3, rotTa_raw, T14);
  G4VSolid* Trd12 = new G4SubtractionSolid(nameHaube, Trd1, Trd2, rotTa_raw, T14);

  G4LogicalVolume* logicTrdAl = new G4LogicalVolume(Trd12, materials_.Haube(), nameHaube);
  G4LogicalVolume* logicTrdB =
      new G4LogicalVolume(Trd23, materials_.Converter(), nameHaubeConverter);

  G4LogicalVolume* logicTrdCathodeC1 =
      new G4LogicalVolume(Trd5, materials_.Converter(), nameCathodeConverterP1);
  G4LogicalVolume* logicTrdCathodeC2 =
      new G4LogicalVolume(Trd6, materials_.Converter(), nameCathodeConverterP0);

  G4LogicalVolume* logicTrdCathodeS =
      new G4LogicalVolume(Trd4, materials_.Haube(), nameCathodeSubstrate);
  G4LogicalVolume* logicBShield =
      new G4LogicalVolume(Bshield, materials_.NonConverter(), nameShielding);

  // Assemble one full segment: Al haube, B coating, cathode substrate, and dual cathode coatings.
  // Using raw pointers (not deleted) so assemblies persist for Geant4 geometry lifetime.
  G4AssemblyVolume* assemblySegment = new G4AssemblyVolume();
  G4AssemblyVolume* assemblyModule = new G4AssemblyVolume();

  rotT13->rotateY(90. * deg);
  rotT13->rotateX(90. * deg);
  G4RotationMatrix* rotT13_raw = rotT13.get();  // raw pointer for placements

  Th.setX(Alz);
  Th.setY(0.);
  Th.setZ(0.);
  ThC1.setX(Alz);
  ThC1.setZ(0.);
  ThC1.setY(CathSubstrX1 + CathConvX1);
  ThC2.setX(Alz);
  ThC2.setZ(0.);
  ThC2.setY(-(CathSubstrX1 + CathConvX1));

  assemblySegment->AddPlacedVolume(logicTrdAl, Th, rotT13_raw);
  assemblySegment->AddPlacedVolume(logicTrdB, Th, rotT13_raw);
  assemblySegment->AddPlacedVolume(logicTrdCathodeC1, ThC1, rotT13_raw);
  assemblySegment->AddPlacedVolume(logicTrdCathodeC2, ThC2, rotT13_raw);
  assemblySegment->AddPlacedVolume(logicTrdCathodeS, Th, rotT13_raw);

  Th.setX(2 * Alz + config_.shieldz);
  Th.setY(0.);
  Th.setZ(0.);

  assemblySegment->AddPlacedVolume(logicBShield, Th, rotT13_raw);

  G4double voxelYd = 4 * CathConvX1 + 2 * CathSubstrX1; // lower gas section offset
  G4double voxelYu = 2 * CathConvX1 + 2 * CathSubstrX1; // upper gas section offset

  G4cout << "   " << G4endl;

  std::vector<G4double> voxelXXM(config_.n_wiresM + 1, 0.);

  for (G4int j = 1; j <= config_.n_wiresM; j++) {
    voxelXXM[j] = config_.Althick + config_.Bthick + config_.gas_conv_gap
                  + (j - 1) * wireLayerDepth + wireLayerDepth / 2;
  }

  G4cout << "   " << G4endl;

  // One entry per voxel added to the segment assembly, holding the very transform
  // handed to AddPlacedVolume. The lookup table is built by composing these with the
  // segment and module transforms below, so it reports where volumes were actually
  // placed instead of recomputing the placement from a second copy of the maths.
  struct LocalVoxel
  {
    G4int side;   // gas section: 1 top (TL/TR), 0 bottom (BL/BR), as _P in the volume name
    G4int strip;  // segment strip, 0-based
    G4int wire;   // wire, 0-based
    G4Transform3D transform;
  };
  std::vector<LocalVoxel> localVoxels;
  localVoxels.reserve(4 * (config_.n_stripsM / 2) * config_.n_wiresM);

  // Place voxel logical volumes into the segment assembly.
  for (G4int voxel = 1; voxel <= config_.n_stripsM / 2; voxel++) {
    for (G4int j = 1; j <= config_.n_wiresM; j++) {
      TGL.setX(voxelXXM[j]);
      TGL.setY(voxelYu);
      TGL.setZ(mantleVoxels.centreHeight[voxel][j]);

      assemblySegment->AddPlacedVolume(mantleVoxels.logicTrdGLtopleft[voxel][j], TGL, rotGL_raw);
      localVoxels.push_back({1, mantleVoxels.LeftStrip(voxel), j - 1,
                             G4Transform3D(*rotGL_raw, TGL)});

      TGL.setY(-voxelYd);
      TGL.setZ(mantleVoxels.centreHeight[voxel][j]);

      assemblySegment->AddPlacedVolume(mantleVoxels.logicTrdGLbottomleft[voxel][j], TGL, rotGL_raw);
      localVoxels.push_back({0, mantleVoxels.LeftStrip(voxel), j - 1,
                             G4Transform3D(*rotGL_raw, TGL)});

      TGL.setY(voxelYu);
      TGL.setZ(-mantleVoxels.centreHeight[voxel][j]);

      assemblySegment->AddPlacedVolume(mantleVoxels.logicTrdGLtopright[voxel][j], TGL, rotGL_raw);
      localVoxels.push_back({1, mantleVoxels.RightStrip(voxel), j - 1,
                             G4Transform3D(*rotGL_raw, TGL)});

      TGL.setY(-voxelYd);
      TGL.setZ(-mantleVoxels.centreHeight[voxel][j]);

      assemblySegment->AddPlacedVolume(mantleVoxels.logicTrdGLbottomright[voxel][j], TGL, rotGL_raw);
      localVoxels.push_back({0, mantleVoxels.RightStrip(voxel), j - 1,
                             G4Transform3D(*rotGL_raw, TGL)});
    }
  }

  // Unread gas beyond the outermost strips. The strips cover the angles up to
  // n_stripsM/2 * dthetaM (45.02 deg) on either side of the segment's middle plane, seen from
  // the sample, while the lining of the haube's side walls lies at 47.0 to 47.7 deg. In the
  // real detector the band in between is counting gas without strips and competing electric field
  // of anode wires on opposite sides of the cathode. This means that probably little that converts
  // there is recorded. One gas slab fills the band at each end of the segment: its name lacks
  // "GasLayer", so SteppingAction ignores what is deposited in it, and a fragment from the side
  // lining in the band loses its energy in this gas instead of crossing vacuum to the voxels of
  // strips 0 and n_stripsM - 1.
  //
  // The slabs are built in the haube's frame (x thickness, y height, z depth), where the sample
  // lies at z = -Alz - dist_det. The outer side faces of the outermost voxels lie in the plane
  // through the sample at that angle; the slab's inner face is parallel to it, gas_conv_gap
  // further out. Its other faces lie gas_conv_gap inside the B4C lining, and the cathode, which
  // ends margin short of the lining and so reaches into the band, is cut out with gas_conv_gap
  // around it. Local +y is the side of strips 96 to 191 (the L half).
  const G4double gap = config_.gas_conv_gap;
  const G4double tanStripEdge = tan(config_.n_stripsM / 2 * config_.dthetaM);
  const G4double sampleZ = -Alz - config_.dist_det;
  auto slabInnerHeight = [&](G4double z) {
    return tanStripEdge * (z - sampleZ) + gap * std::sqrt(1 + tanStripEdge * tanStripEdge);
  };
  // Inner surface of the B4C lining: half-height Gy and half-thickness Gx, linear in z.
  const G4double gasSlopeY = (Gy2 - Gy1) / (2 * Gz);
  auto slabOuterHeight = [&](G4double z) {
    return Gy1 + gasSlopeY * (z + Gz) - gap * std::sqrt(1 + gasSlopeY * gasSlopeY);
  };
  auto slabHalfThickness = [&](G4double z) {
    return Gx1 + liningSlope * (z + Gz) - gap * std::sqrt(1 + liningSlope * liningSlope);
  };

  // Cathode with both coatings, widened by gap and extended along the depth to the lining.
  const G4double cathodeSlopeY = (CathSubstrY2 - CathSubstrY1) / (2 * CathSubstrZ);
  auto cathodeCutHalfHeight = [&](G4double z) {
    return CathSubstrY1 + cathodeSlopeY * (z + CathSubstrZ)
           + gap * std::sqrt(1 + cathodeSlopeY * cathodeSlopeY);
  };
  const G4double cathodeCutHalfThickness = CathSubstrX1 + 2 * CathConvX1 + gap;
  G4VSolid* cathodeCut = new G4Trd("Cathode Cut", cathodeCutHalfThickness,
                                   cathodeCutHalfThickness, cathodeCutHalfHeight(-Gz),
                                   cathodeCutHalfHeight(Gz), Gz);

  const G4double slabHalfDepth = Gz - gap;
  G4VisAttributes* unreadGasVis = new G4VisAttributes(G4VisAttributes::GetInvisible());
  for (G4int side : {-1, 1}) {
    // G4Trap from its corners: at each depth end the lower y edge first, then the upper one,
    // each from -x to +x. slabCentreY is the mean height of the corners; the solid is built
    // around it and placed there.
    G4ThreeVector slabCorners[8];
    G4double slabCentreY = 0.;
    for (G4int zEnd : {0, 1}) {
      const G4double z = (zEnd == 0 ? -1 : 1) * slabHalfDepth;
      const G4double yLow = side > 0 ? slabInnerHeight(z) : -slabOuterHeight(z);
      const G4double yHigh = side > 0 ? slabOuterHeight(z) : -slabInnerHeight(z);
      const G4double x = slabHalfThickness(z);
      slabCorners[4 * zEnd + 0] = G4ThreeVector(-x, yLow, z);
      slabCorners[4 * zEnd + 1] = G4ThreeVector(x, yLow, z);
      slabCorners[4 * zEnd + 2] = G4ThreeVector(-x, yHigh, z);
      slabCorners[4 * zEnd + 3] = G4ThreeVector(x, yHigh, z);
      slabCentreY += (yLow + yHigh) / 4;
    }
    for (G4ThreeVector& c : slabCorners) c.setY(c.y() - slabCentreY);

    const G4String nameUnreadGas = "Unread Gas" + tag + (side < 0 ? "_slo" : "_shi");
    G4VSolid* slab = new G4Trap("Unread Gas Slab", slabCorners);
    G4VSolid* unreadGas = new G4SubtractionSolid(nameUnreadGas, slab, cathodeCut, nullptr,
                                                 G4ThreeVector(0., -slabCentreY, 0.));
    G4LogicalVolume* logicUnreadGas =
        new G4LogicalVolume(unreadGas, materials_.Gas(), nameUnreadGas);
    logicUnreadGas->SetVisAttributes(unreadGasVis);
    G4ThreeVector slabPosition =
        G4ThreeVector(Alz, 0., 0.) + *rotT13_raw * G4ThreeVector(0., slabCentreY, 0.);
    assemblySegment->AddPlacedVolume(logicUnreadGas, slabPosition, rotT13_raw);
  }

  // Transverse width of one segment, summed over the parts actually placed: the two
  // gas sections, the central cathode between them, and the two haube walls outside.
  // GLy1 is the G4Trap half-length spanning BOTH gas sections before the cathode cut, so a
  // gas section is GLy1 + CathSubstrX1; the lower gas section keeps one Bthick more.
  const G4double gasSectionTop = mantleVoxels.GLy1[1][config_.n_wiresM] + CathSubstrX1;
  const G4double gasSectionBottom = gasSectionTop + config_.Bthick;
  const G4double centralCathode = config_.Althick + 2 * config_.Bthick;
  const G4double haubeWalls = 2 * (config_.Althick + config_.Bthick);
  G4double distY_seg = gasSectionTop + gasSectionBottom + centralCathode + haubeWalls;

  G4cout << "distY_seg (mm) = " << distY_seg * mm << G4endl;

  G4double seg_middle = config_.dist_det + Alz + config_.shieldz;
  G4cout << "seg_middle (mm) = " << seg_middle * mm << G4endl;

  // Angular pitch between neighbouring segments.
  //
  // A segment is a WEDGE: the haube is 2*Alx1 = 15.2 mm thick at its inner face and
  // 2*Alx2 = 22.8 mm at its outer face. Thickness and available arc both grow with
  // radius, but not at the same rate, so one radius binds — the outer one. A pitch that
  // fits at a smaller radius (e.g. seg_middle) overlaps further out: at 1.125 deg the
  // outer arc is 20.71 mm for a 22.8 mm wedge, which macros/check_mantle_overlaps.mac
  // reports as a 151 um haube-to-haube overlap. seg_dist is therefore the air gap at
  // the outer face, where the walls are closest; the result is 1.24913 deg.
  const G4double r_outer = config_.dist_det + 2 * Alz;
  const G4double seg_thick_outer = 2 * Alx2;
  G4double st_angle = asin((seg_thick_outer + config_.seg_dist) / r_outer) * 180 / M_PI;
  G4cout << "segment thickness at outer face (mm) = " << seg_thick_outer * mm
         << ", inner face (mm) = " << 2 * Alx1 * mm << G4endl;

  G4cout << "solid angle covered by a segment is = " << st_angle << G4endl;

  // Ring start angle (degrees). The inner-face centres of the full ring's first and last
  // segments sit respectively at init_angle and init_angle + (no_modulesM*nM - 1)*st_angle:
  // no_modulesM*nM segments are separated by one step fewer. Putting their midpoint at
  // 90 deg centres the ring's opening on 270 deg.
  const G4double init_angle = 90. - (config_.no_modulesM * config_.nM - 1) * st_angle / 2;
  G4cout << "ring start angle (deg) = " << init_angle << G4endl;
  G4cout << " " << G4endl;

  std::vector<G4double> segX(config_.nM + 1, 0.);
  std::vector<G4double> segY(config_.nM + 1, 0.);

  // Retained alongside the assembly so the lookup table can compose the very same
  // transforms rather than re-deriving them (see localVoxels above).
  std::vector<G4Transform3D> segmentTransforms;
  std::vector<G4Transform3D> moduleTransforms;

  // Place segments around the sample to form one module.
  for (G4int copyNoZ = 1; copyNoZ <= config_.nM; copyNoZ++) {
    segX[copyNoZ] = config_.dist_det * cos((copyNoZ - 1) * st_angle * M_PI / 180);
    segY[copyNoZ] = config_.dist_det * sin((copyNoZ - 1) * st_angle * M_PI / 180);

    Ts.setX(segX[copyNoZ]);
    Ts.setY(segY[copyNoZ]);
    Ts.setZ(0.);

    auto Rsa = std::make_unique<G4RotationMatrix>();
    Rsa->rotateZ(((copyNoZ - 1) * st_angle - config_.tilt_theta) * deg);

    assemblyModule->AddPlacedAssembly(assemblySegment, Ts, Rsa.get());
    segmentTransforms.emplace_back(*Rsa, Ts);
  }

  // Replicate modules around the sample axis, over this build's module window.
  //
  // copyMod is the ABSOLUTE 1-based module number, so both the ring angle and the copy
  // numbers handed to MakeImprint are the ones a full build would give this module.
  // The imprint counter, by contrast, is local: it starts at 0 however narrow the window
  // is, so EventAction adds module_first_ to recover the absolute module number.
  for (G4int j = 0; j < module_count_; j++) {
    const G4int copyMod = module_first_ + j + 1;
    auto Rsb = std::make_unique<G4RotationMatrix>();
    Rsb->rotateZ(((copyMod - 1) * config_.nM * st_angle) * deg + init_angle * deg);

    Tsm.setX(0.);
    Tsm.setY(0.);
    Tsm.setZ(0.);

    assemblyModule->MakeImprint(world, Tsm, Rsb.get(), copyMod, false);
    moduleTransforms.emplace_back(*Rsb, Tsm);
  }

  // Generate lookup-table voxel centers used for TOF path-length corrections.
  // World centre = module transform * segment transform * voxel transform, the same
  // composition G4AssemblyVolume::MakeImprint performs on the same objects, so the
  // table cannot describe a voxel anywhere other than where one was placed.
  std::vector<VoxelRecord> records;
  records.reserve(moduleTransforms.size() * segmentTransforms.size() * localVoxels.size());

  for (std::size_t m = 0; m < moduleTransforms.size(); ++m) {
    for (std::size_t s = 0; s < segmentTransforms.size(); ++s) {
      const G4Transform3D moduleSegment = moduleTransforms[m] * segmentTransforms[s];
      for (const LocalVoxel& v : localVoxels) {
        const G4ThreeVector centre = (moduleSegment * v.transform).getTranslation();
        records.push_back({PowtexDetectorIds::kMantle,
                           PowtexDetectorIds::kMantleType,
                           module_first_ + static_cast<G4int>(m),
                           static_cast<G4int>(s),
                           v.side,
                           v.strip,
                           v.wire,
                           centre.x() / mm,
                           centre.y() / mm,
                           centre.z() / mm});
      }
    }
  }

  // These centres equal the placed gas volumes exactly (compared through
  // G4AssemblyVolume::GetVolumesIterator(): same count, 0 mm difference). Repeat that
  // comparison after changing this loop.
  WriteLookupTable(PowtexDetectorIds::kMantleLookupTableFile, records, "Mantle");

  // Visualization attributes for quick geometry debugging.
  // Using raw new (not deleted) because they have to outlive the logical volumes.
  G4VisAttributes* TrAlu_vat = new G4VisAttributes(vis_.haube);
  G4VisAttributes* TrBor_vat = new G4VisAttributes(vis_.converter);
  G4VisAttributes* TrBShield_vat = new G4VisAttributes(vis_.shield);

  logicTrdB->SetVisAttributes(TrBor_vat);
  logicTrdCathodeC1->SetVisAttributes(TrBor_vat);
  logicTrdCathodeC2->SetVisAttributes(TrBor_vat);
  logicTrdAl->SetVisAttributes(TrAlu_vat);
  logicTrdCathodeS->SetVisAttributes(TrAlu_vat);
  logicBShield->SetVisAttributes(TrBShield_vat);
}
