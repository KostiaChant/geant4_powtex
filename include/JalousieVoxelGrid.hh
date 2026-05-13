//******************************************************************************
// JalousieVoxelGrid.hh
//
// Helper container for building Jalousie-style gas voxels.
//******************************************************************************
#ifndef JalousieVoxelGrid_h
#define JalousieVoxelGrid_h 1

#include "globals.hh"
#include "G4Colour.hh"
#include "G4RotationMatrix.hh"
#include "G4ThreeVector.hh"

#include <vector>

class G4LogicalVolume;
class G4Material;

/// Stores gas voxel logical volumes and derived dimensions.
///
/// Indexing is 1-based for compatibility with legacy loops.
class JalousieVoxelGrid
{
  public:
    JalousieVoxelGrid(G4int strip_count_half, G4int wire_count);

    void Build(G4double dist_det,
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
               const G4Colour& bottom_right_vis);

    G4int StripCountHalf() const;
    G4int WireCount() const;

    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLtopleft;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLbottomleft;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLbottomright;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLtopright;

    std::vector<std::vector<G4double>> GLx1;
    std::vector<std::vector<G4double>> GLx2;
    std::vector<std::vector<G4double>> GLy1;
    std::vector<std::vector<G4double>> GLy2;
    std::vector<std::vector<G4double>> GLz;

  private:
    G4int strip_count_half_ = 0;
    G4int wire_count_ = 0;
};

#endif
