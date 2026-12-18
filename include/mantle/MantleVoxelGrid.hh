//******************************************************************************
// MantleVoxelGrid.hh
//
// Helper container for building Jalousie-style gas voxels.
//******************************************************************************
#ifndef MantleVoxelGrid_h
#define MantleVoxelGrid_h 1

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
class MantleVoxelGrid
{
  public:
    MantleVoxelGrid(G4int strip_count_half, G4int wire_count);

    /// wireStackDistance: distance from the sample to the front of wire layer 0, measured along
    /// the segment's depth direction.
    void Build(G4double wireStackDistance,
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
               const G4Colour& bottom_right_vis);

    G4int StripCountHalf() const;
    G4int WireCount() const;

    /// Segment strip number (0-based, 0..2*strip_count_half-1) of half-strip index i
    /// (1 at the segment centre, strip_count_half at its edge): the left voxels (TL/BL)
    /// count up from the centre, the right voxels (TR/BR) count down, so the two strips
    /// at the centre are strip_count_half - 1 (right) and strip_count_half (left).
    G4int LeftStrip(G4int i) const { return strip_count_half_ + i - 1; }
    G4int RightStrip(G4int i) const { return strip_count_half_ - i; }

    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLtopleft;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLbottomleft;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLbottomright;
    std::vector<std::vector<G4LogicalVolume*>> logicTrdGLtopright;

    std::vector<std::vector<G4double>> GLx1;
    std::vector<std::vector<G4double>> GLx2;
    std::vector<std::vector<G4double>> GLy1;
    std::vector<std::vector<G4double>> GLy2;
    std::vector<std::vector<G4double>> GLz;
    /// Height of the voxel's centre (half-way through its wire layer) above the segment's middle
    /// plane, the plane through the sample perpendicular to the beam (for the right voxels, below).
    std::vector<std::vector<G4double>> centreHeight;

  private:
    G4int strip_count_half_ = 0;
    G4int wire_count_ = 0;
};

#endif
