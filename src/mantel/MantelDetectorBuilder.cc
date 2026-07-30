//******************************************************************************
// MantelDetectorBuilder.cc
//******************************************************************************
#include "mantel/MantelDetectorBuilder.hh"

#include "JalousieVoxelGrid.hh"
#include "mantel/MantelLookupTableWriter.hh"

#include "G4AssemblyVolume.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4RotationMatrix.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Trd.hh"
#include "G4Trap.hh"
#include "G4VisAttributes.hh"
#include "G4ios.hh"

#include <cmath>
#include <memory>

MantelDetectorBuilder::MantelDetectorBuilder(const MantelConfig& config,
                                             const PowtexMaterialsCatalog& materials,
                                             const MantelVisualization& vis)
    : config_(config), materials_(materials), vis_(vis)
{
}

void MantelDetectorBuilder::Construct(G4LogicalVolume* world)
{
  G4cout << "   " << G4endl;
  G4cout << " *******The Powtex Mantel detector*******" << G4endl;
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

  // Cathode substrate and coating dimensions with configurable clearances.
  G4double CathSubstrY1 = By1 - config_.margin;
  G4double CathSubstrY2 = By2 - config_.margin;
  G4double CathSubstrZ = Bz - config_.marginz;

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
  JalousieVoxelGrid mantelVoxels(config_.n_stripsM / 2, config_.n_wiresM);

  // Available gas width after removing cathode substrate and converter layers.
  G4double xx1 = (Gx1 - 2 * CathConvX1 - 3 * CathSubstrX1);
  G4double xx2 = (Gx2 - 2 * CathConvX2 - 3 * CathSubstrX2);
  G4double ixx = (xx2 - xx1) / 2 / config_.n_wiresM;  // wire pitch
  G4double izz = 2 * Gz / config_.n_wiresM - 0.1 * mm; // margin to avoid overlaps

  G4cout << "strip = 1 is in the centre of the segment, strip = 16 is at the edge. " << G4endl;
  G4cout << "wire = 1 is closest to the sample, wire =16 is closest to the shielding. " << G4endl;
  G4cout << "   " << G4endl;
  G4cout << "depth of a voxel (izz) is " << izz * mm << G4endl;
  G4cout << "   " << G4endl;

  // Build gas voxels for all strip/wire indices in one segment.
  mantelVoxels.Build(config_.dist_det,
                     config_.dthetaM,
                     xx1,
                     ixx,
                     izz,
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
  G4VSolid* Trd4 = new G4Trd("Cathode Substrate", CathSubstrX1, CathSubstrX2,
                             CathSubstrY1, CathSubstrY2, CathSubstrZ);
  G4VSolid* Trd5 = new G4Trd("Cathode Converter C1", CathConvX1, CathConvX2,
                             CathConvY1, CathConvY2, CathConvZ);
  G4VSolid* Trd6 = new G4Trd("Cathode Converter C2", CathConvX1, CathConvX2,
                             CathConvY1, CathConvY2, CathConvZ);

  G4VSolid* Bshield = new G4Trd("Shield Box", Alx2, Alx2, Aly2, Aly2, config_.shieldz);

  // Wall coatings from boolean subtraction of nested trapezoids on both detector walls.
  G4VSolid* Trd23 = new G4SubtractionSolid("B-G", Trd2, Trd3, rotTa_raw, T14);
  G4VSolid* Trd12 = new G4SubtractionSolid("Al-B", Trd1, Trd2, rotTa_raw, T14);

  G4LogicalVolume* logicTrdAl = new G4LogicalVolume(Trd12, materials_.Haube(), "Substrate Haube");
  G4LogicalVolume* logicTrdB = new G4LogicalVolume(Trd23, materials_.Converter(), "Converter Haube");

  G4LogicalVolume* logicTrdCathodeC1 =
      new G4LogicalVolume(Trd5, materials_.Converter(), "Converter Cathode1");
  G4LogicalVolume* logicTrdCathodeC2 =
      new G4LogicalVolume(Trd6, materials_.Converter(), "Converter Cathode2");

  G4LogicalVolume* logicTrdCathodeS =
      new G4LogicalVolume(Trd4, materials_.Haube(), "Substrate Cathode");
  G4LogicalVolume* logicBShield =
      new G4LogicalVolume(Bshield, materials_.NonConverter(), "Shielding");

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

  G4double voxelYd = 4 * CathConvX1 + 2 * CathSubstrX1; // lower bank offset
  G4double voxelYu = 2 * CathConvX1 + 2 * CathSubstrX1; // upper bank offset

  G4cout << "   " << G4endl;

  std::vector<G4double> voxelXXM(config_.n_wiresM + 1, 0.);
  std::vector<G4double> voxelYYM(config_.n_wiresM + 1, 0.);
  std::vector<std::vector<G4double>> voxelZZM(
      config_.n_stripsM / 2 + 1,
      std::vector<G4double>(config_.n_wiresM + 1, 0.));

  for (G4int j = 1; j <= config_.n_wiresM; j++) {
    voxelZZM[1][j] = 0.5 * mantelVoxels.GLx2[1][j];
    voxelYYM[j] = (mantelVoxels.GLy1[1][j] + mantelVoxels.GLy2[1][j]);
    voxelXXM[j] = config_.Althick + config_.Bthick + (j - 1) * izz + izz / 2;
  }

  G4cout << "   " << G4endl;

  for (G4int j = 1; j <= config_.n_wiresM; j++) {
    for (G4int voxel = 1; voxel < config_.n_stripsM / 2; voxel++) {
      voxelZZM[voxel + 1][j] = voxelZZM[voxel][j] + mantelVoxels.GLx2[voxel + 1][j];
    }
  }

  G4cout << "   " << G4endl;

  // Place voxel logical volumes into the segment assembly.
  for (G4int voxel = 1; voxel <= config_.n_stripsM / 2; voxel++) {
    for (G4int j = 1; j <= config_.n_wiresM; j++) {
      TGL.setX(voxelXXM[j]);
      TGL.setY(voxelYu);
      TGL.setZ(voxelZZM[voxel][j]);

      assemblySegment->AddPlacedVolume(mantelVoxels.logicTrdGLtopleft[voxel][j], TGL, rotGL_raw);

      TGL.setY(-voxelYd);
      TGL.setZ(voxelZZM[voxel][j]);

      assemblySegment->AddPlacedVolume(mantelVoxels.logicTrdGLbottomleft[voxel][j], TGL, rotGL_raw);

      TGL.setY(voxelYu);
      TGL.setZ(-voxelZZM[voxel][j]);

      assemblySegment->AddPlacedVolume(mantelVoxels.logicTrdGLtopright[voxel][j], TGL, rotGL_raw);

      TGL.setY(-voxelYd);
      TGL.setZ(-voxelZZM[voxel][j]);

      assemblySegment->AddPlacedVolume(mantelVoxels.logicTrdGLbottomright[voxel][j], TGL, rotGL_raw);
    }
  }

  // Compute angular width covered by one segment (including clearance).
  G4double distY_seg = 2 * mantelVoxels.GLy1[1][config_.n_wiresM] +
                       4 * (config_.Althick + config_.Bthick) + voxelYd;

  G4cout << "distY_seg (mm) = " << distY_seg * mm << G4endl;

  G4double seg_middle = config_.dist_det + Alz + config_.shieldz;
  G4cout << "seg_middle (mm) = " << seg_middle * mm << G4endl;

  G4double st_angle = asin((distY_seg + config_.seg_dist) / seg_middle) * 180 / M_PI;

  G4cout << "solid angle covered by a segment is = " << st_angle << G4endl;
  G4cout << " " << G4endl;

  std::vector<G4double> segX(config_.nM + 1, 0.);
  std::vector<G4double> segY(config_.nM + 1, 0.);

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
  }

  // Replicate modules around the sample axis.
  for (G4int copyMod = 1; copyMod <= config_.no_modulesM; copyMod++) {
    auto Rsb = std::make_unique<G4RotationMatrix>();
    Rsb->rotateZ(-((copyMod - 1) * config_.nM * st_angle) * deg + config_.init_angleM * deg);

    Tsm.setX(0.);
    Tsm.setY(0.);
    Tsm.setZ(0.);

    assemblyModule->MakeImprint(world, Tsm, Rsb.get(), copyMod, false);
  }

  // Generate lookup-table voxel centers used for TOF path-length corrections.
  const char* outform2 = "%4d  %4d  %4d  %4d   %4d   %4d     %8.3f    %8.3f   %8.3f\n";
  MantelLookupTableWriter writer(outform2);
  writer.Write(PowtexDetectorIds::kMantelLookupTableFile,
               config_.no_modulesM,
               config_.nM,
               config_.n_wiresM,
               config_.n_stripsM,
               st_angle,
               config_.tilt_theta,
               config_.init_angleM,
               segX,
               segY,
               voxelXXM,
               voxelYYM,
               voxelZZM,
               voxelYu,
               voxelYd);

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
