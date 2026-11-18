//******************************************************************************
// MantelLookupTableWriter.hh
//
// Writes Mantel voxel lookup tables used by analysis scripts.
//******************************************************************************
#ifndef MantelLookupTableWriter_h
#define MantelLookupTableWriter_h 1

#include "globals.hh"

#include <string>
#include <vector>

/// One lookup-table row: a Mantel gas-voxel centre in world coordinates.
///
/// Filled by MantelDetectorBuilder from the same G4Transform3D objects it hands
/// to G4AssemblyVolume, so a row cannot describe a place where no volume was put.
/// The writer only formats; it does no geometry. Mirrors SumoVoxelRecord.
struct MantelVoxelRecord
{
  G4int detID;    ///< detector-type id (7 = Mantel)
  G4int sector;   ///< sector number; always 1 for the Mantel
  G4int module;   ///< ABSOLUTE module index 1..no_modulesM, independent of the build's
                  ///< MantelConfig module window
  G4int segment;  ///< segment index within the module, 1..nM
  G4int wire;     ///< wire index j, 1..n_wiresM
  G4int strip;    ///< half-strip index k, 1..n_stripsM/2
  G4int counter;  ///< voxel quadrant: 1 TL, 2 TR, 3 BL, 4 BR
  G4double x;     ///< world x [mm]
  G4double y;     ///< world y [mm]
  G4double z;     ///< world z [mm]
};

/// Helper responsible for writing the Mantel lookup table in the legacy format.
class MantelLookupTableWriter
{
  public:
    explicit MantelLookupTableWriter(const char* format);

    /// Append all records to @p file_path (cleared before each geometry build in
    /// PowtexConstruction::Construct()). The module column is written as
    /// module*100 + segment, the form ReadLookupTable.C expects.
    void Write(const std::string& file_path,
               const std::vector<MantelVoxelRecord>& records) const;

  private:
    const char* format_;
};

#endif
