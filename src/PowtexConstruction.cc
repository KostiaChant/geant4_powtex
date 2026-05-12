//******************************************************************************
// PowtexConstruction.cc
//
// Top-level detector construction for Powtex.
//
// This file prepares global geometry/material parameters and delegates the
// detailed Mantel segment/module construction to PowtexMantelConstruct.icc.
//
// 1.00 IS, FRM2, 2013:  First version.
//******************************************************************************
//
#include "PowtexConstruction.hh"
#include "DefineUserGas.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

#include "G4Element.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4NistMaterialBuilder.hh"
#include "G4NistElementBuilder.hh"
#include "G4MaterialTable.hh"

#include "G4Box.hh"
#include "G4Ellipsoid.hh"
#include "G4Sphere.hh"
#include "G4Tubs.hh"
#include "G4Cons.hh"
#include "G4Polyhedra.hh"
#include "G4LogicalVolume.hh"
#include "G4RotationMatrix.hh"
#include "G4ThreeVector.hh"
#include "G4Transform3D.hh"
#include "G4PVPlacement.hh"
#include "G4VisAttributes.hh"
#include "G4Colour.hh"
#include "G4PVParameterised.hh"

#include "G4MultiUnion.hh"

#include "G4UnitsTable.hh"

#include "G4SubtractionSolid.hh"
#include "G4UnionSolid.hh"
#include "G4AssemblyVolume.hh"
#include "G4GenericTrap.hh"
#include "G4TwoVector.hh"
#include "G4Trd.hh"
#include "G4Trap.hh"


#include <vector>
#include "globals.hh"
#include "G4ios.hh"


using namespace std;

namespace {

constexpr int kMaxStripHalf = 100;
constexpr int kMaxWire = 20;

// Shared voxel grid representation for Jalousie-style detectors.
struct JalousieVoxelGrid
{
  G4LogicalVolume* logicTrdGLtopleft[kMaxStripHalf][kMaxWire];
  G4LogicalVolume* logicTrdGLbottomleft[kMaxStripHalf][kMaxWire];
  G4LogicalVolume* logicTrdGLbottomright[kMaxStripHalf][kMaxWire];
  G4LogicalVolume* logicTrdGLtopright[kMaxStripHalf][kMaxWire];

  G4double GLx1[kMaxStripHalf][kMaxWire];
  G4double GLx2[kMaxStripHalf][kMaxWire];
  G4double GLy1[kMaxStripHalf][kMaxWire];
  G4double GLy2[kMaxStripHalf][kMaxWire];
  G4double GLz[kMaxStripHalf][kMaxWire];
};

void BuildJalousieGasVoxels(
    JalousieVoxelGrid& grid,
    G4int strip_count_half,
    G4int wire_count,
    G4double dist_det,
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

  for (G4int i = 1; i <= strip_count_half; i++) {
    for (G4int j = 1; j <= wire_count; j++) {
      grid.GLz[i][j] = izz / 2;
      grid.GLy1[i][j] = xx1 + (j - 1) * ixx;
      grid.GLy2[i][j] = xx1 + j * ixx;
      grid.GLx1[i][j] = (dist_det + (j - 1) * izz) * (tan(i * dtheta) - tan((i - 1) * dtheta));
      grid.GLx2[i][j] = (dist_det + j * izz) * (tan(i * dtheta) - tan((i - 1) * dtheta));

      G4Trap* trdGLleft = new G4Trap(
          "Gas Layers",
          grid.GLz[i][j],
          -i * dtheta,
          0.,
          grid.GLy1[i][j],
          grid.GLx1[i][j] / 2,
          grid.GLx1[i][j] / 2,
          0.,
          grid.GLy2[i][j],
          grid.GLx2[i][j] / 2,
          grid.GLx2[i][j] / 2,
          0.);

      G4Trap* trdGLright = new G4Trap(
          "Gas Layers",
          grid.GLz[i][j],
          i * dtheta,
          0.,
          grid.GLy1[i][j],
          grid.GLx1[i][j] / 2,
          grid.GLx1[i][j] / 2,
          0.,
          grid.GLy2[i][j],
          grid.GLx2[i][j] / 2,
          grid.GLx2[i][j] / 2,
          0.);

        G4VSolid* layerTopLeft = new G4SubtractionSolid(
          "LayerTopLeft",
          trdGLleft,
          cutBox,
          rotTa,
          cut_top);
        G4VSolid* layerTopRight = new G4SubtractionSolid(
          "LayerTopRight",
          trdGLright,
          cutBox,
          rotTa,
          cut_top);
        G4VSolid* layerBottomLeft = new G4SubtractionSolid(
          "LayerBottomLeft",
          trdGLleft,
          cutBox,
          rotTa,
          cut_bottom);
        G4VSolid* layerBottomRight = new G4SubtractionSolid(
          "LayerBottomRight",
          trdGLright,
          cutBox,
          rotTa,
          cut_bottom);

      grid.logicTrdGLtopleft[i][j] = new G4LogicalVolume(layerTopLeft, gas_mat, "GasLayer_TL_M");
      grid.logicTrdGLbottomleft[i][j] = new G4LogicalVolume(layerBottomLeft, gas_mat, "GasLayer_BL_M");
      grid.logicTrdGLtopright[i][j] = new G4LogicalVolume(layerTopRight, gas_mat, "GasLayer_TR_M");
      grid.logicTrdGLbottomright[i][j] = new G4LogicalVolume(layerBottomRight, gas_mat, "GasLayer_BR_M");

      // After the 90-deg segment rotation, top maps to "left" and bottom to "right".
      grid.logicTrdGLtopleft[i][j]->SetVisAttributes(top_left_vis);
      grid.logicTrdGLbottomleft[i][j]->SetVisAttributes(bottom_left_vis);
      grid.logicTrdGLtopright[i][j]->SetVisAttributes(top_right_vis);
      grid.logicTrdGLbottomright[i][j]->SetVisAttributes(bottom_right_vis);
    }
  }
}

void WriteMantelLookupTable(
    const char* file_path,
    const char* outform2,
    G4int no_modules,
    G4int n_segments,
    G4int n_wires,
    G4int n_strips,
    G4double st_angle,
    G4double tilt_theta,
    G4double init_angle,
    const double* segX,
    const double* segY,
    const double* voxelXXM,
    const double* voxelYYM,
    const double (*voxelZZM)[33],
    G4double voxelYu,
    G4double voxelYd)
{
  FILE* oFile = fopen(file_path, "a");
  if (oFile == nullptr) {
    G4cerr << "Failed to open lookup-table file: " << file_path << G4endl;
    return;
  }

  const G4double module_angle = n_segments * st_angle;

  // Quadrant 1: top-left voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_c;
          G4double sz = voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, outform2, 7, 1, 100 * md + i, j, k, 1, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the top left voxel info done!" << G4endl;

  // Quadrant 2: top-right voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_c;
          G4double sz = -voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, outform2, 7, 1, 100 * md + i, j, k, 2, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the top right voxel info done!" << G4endl;

  // Quadrant 3: bottom-left voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_c;
          G4double sz = voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, outform2, 7, 1, 100 * md + i, j, k, 3, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the bottom left voxel info done!" << G4endl;

  // Quadrant 4: bottom-right voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_c;
          G4double sz = -voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, outform2, 7, 1, 100 * md + i, j, k, 4, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the bottom right voxel info done!" << G4endl;

  fclose(oFile);
}

} // namespace

PowtexConstruction::PowtexConstruction()

{;}

PowtexConstruction::~PowtexConstruction()
{;}


void PowtexConstruction::DefineMaterials()
{
  // Material members are declared in PowtexMaterials.ihh and assigned in this
  // include to preserve the legacy material-definition workflow.
#include "PowtexMaterials.icc"
}

G4VPhysicalVolume* PowtexConstruction::Construct()
{

    // Visualization palette for geometry inspection runs.

    G4Colour  white   (1.0, 1.0, 1.0) ;
  	G4Colour  grey    (0.5, 0.5, 0.5) ;
  	G4Colour  lgrey   (.85, .85, .85) ;
  	G4Colour  red     (1.0, 0.0, 0.0) ;
  	G4Colour  blue    (0.0, 0.0, 1.0) ;
  	G4Colour  cyan    (0.0, 1.0, 1.0) ;
  	G4Colour  magenta (1.0, 0.0, 1.0) ; 
  	G4Colour  yellow  (1.0, 1.0, 0.0) ;
  	G4Colour  orange  (.75, .55, 0.0) ;
  	G4Colour  lblue   (0.7,  0.77, 0.87) ; // light steel blue
  	G4Colour  lgreen  (0.0, .75, 0.0) ;
  	G4Colour  green   (0.0, 1.0, 0.0) ;
  	G4Colour  brown   (0.7, 0.4, 0.1) ;
  	G4Colour  black   (0.0, 0.0, 0.0) ;


	// Build all detector materials before creating logical volumes.
	DefineMaterials();

  // World volume that hosts all detector components.
  G4Box* solidWorld = new G4Box("World", 5.*m, 5.0*m, 5.*m);
  					       
  G4LogicalVolume* logicWorld = new G4LogicalVolume(solidWorld, world_mat, "World");
  G4VPhysicalVolume* physWorld = new G4PVPlacement(0, G4ThreeVector(0.0, 0.0, 0.0), logicWorld,
			"World", 0, false, 0);

  // Hide world box in visualization so only detector elements are visible.
  (*logicWorld).SetVisAttributes(G4VisAttributes::GetInvisible());


  // Mantel geometry configuration (all dimensions in Geant4 units).
  G4double Bthick = 1.1*um; /* boron converter thickness at normal incidence */
  G4double Althick = 300.*um; /* aluminum cathode thickness */

  G4double shieldz = 5./2*cm; /* boron shielding half-length at detector back */

  G4double tilt_theta = -10.; /* Mantel inclination angle in degrees */
  
  G4int nM = 8;   // number of segments (cassettes) per module
 
  // Assuming that the detector spans 270 degrees in phi
  G4int no_modulesM = 2;  // set 36 to fill the full cylindrical coverage
  
  G4int n_stripsM = 192; // strips per segment (mirrored around center)
  G4int n_wiresM = 16;   // wire layers per segment depth
  
  G4double dist_det = 800*mm;   /* sample-to-segment reference distance */

  G4double init_angleM = 70; // module ring start angle (legacy scan values kept in comment)
  // 122 for the +3*mm setting, 123.2 for the 0*mm setting
  // 70 in Irina Stefanescu's repo, 215.4 to center the opening in negative y direction
  
  G4double dthetaM = 0.469*M_PI/180;  /* angular pitch between neighboring strips */
  
  G4double margin = 10.*mm; // internal clearance in segment side directions
  G4double marginz = 3.*mm; // internal clearance in segment longitudinal direction
  G4double margintb = 1.5*mm; // reserved top/bottom clearance for geometry studies
  G4double seg_dist = 2*mm; // minimum spacing between adjacent segments to avoid overlap
   
  G4double CathSubstrX1 = Althick/2;
  G4double CathSubstrX2 = Althick/2;
  G4double CathConvX1 = Bthick/2;
  G4double CathConvX2 = Bthick/2;
  
  G4double eta_b = 0.;
  G4double eta_t = 0.;
  G4double eta_w = 0.;  
  
  
  // Reused rotations for segment assemblies and gas voxels.
  G4RotationMatrix* rotT13 = new G4RotationMatrix();  // assembly orientation
  G4RotationMatrix* rotTa = new G4RotationMatrix();   // subtraction-solid orientation
  G4RotationMatrix* rotGL = new G4RotationMatrix();   // gas voxel orientation
    
  G4ThreeVector Tvl, Tvr;

  G4ThreeVector T14t,T14b,T14,T14h;
  G4ThreeVector Th,ThC1,ThC2;
    
  G4ThreeVector TGL,Ts,Tsm,Tsc,Tnull;     
  

 // Voxel-center caches used for placement and lookup-table generation.

 static double  voxelZZM[129][33];
 static double  voxelXXM[33];
 static double  voxelYYM[33];

 static double segZ[15];
 static double segX[15];
 static double segY[15];
  
 char const *outform2,*outform3;
 

// Extended NeXus-friendly output (kept for optional debug exports).
 outform3 = "%4d  %4d  %4d   %4d   %4d  %4d   %6.2f    %6.2f    %6.2f   %6.2f   %6.3f    %6.3f    %6.3f    %6.3f    %6.3f \n";
 
// Compact lookup-table format used by ROOT analysis scripts.
 outform2 = "%4d  %4d  %4d  %4d   %4d   %4d     %8.3f    %8.3f   %8.3f\n";


 // Visualization attribute handles filled in the Mantel include.
 G4VisAttributes* TrAlu_vat;
 G4VisAttributes* TrBor_vat;
 G4VisAttributes* TrBShield_vat;
 G4VisAttributes* TrGLbr_vat;
 G4VisAttributes* TrGLbl_vat;
 G4VisAttributes* TrGLur_vat;
 G4VisAttributes* TrGLul_vat;


 // Build Mantel geometry, place assemblies, and write lookup table.
#include "PowtexMantelConstruct.icc"


  // Return pointer to the master world physical volume.
  return physWorld;
}

