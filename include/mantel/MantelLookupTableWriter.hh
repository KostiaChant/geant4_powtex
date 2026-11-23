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
  G4int detector;  ///< detector id (7 = Mantel)
  G4int sector;    ///< ABSOLUTE ring module 0..no_modulesM-1, independent of the build's
                   ///< MantelConfig module window
  G4int cassette;  ///< segment within the module, 0..nM-1
  G4int plane;     ///< gas bank (cathode side) 0/1, as _C in the volume name
  G4int strip;     ///< segment strip, 0..n_stripsM-1
  G4int wire;      ///< wire, 0..n_wiresM-1 (0 closest to the sample)
  G4double x;     ///< world x [mm]
  G4double y;     ///< world y [mm]
  G4double z;     ///< world z [mm]
};

/// Helper responsible for writing the Mantel lookup table.
class MantelLookupTableWriter
{
  public:
    explicit MantelLookupTableWriter(const char* format);

    /// Append all records to @p file_path (cleared before each geometry build in
    /// PowtexConstruction::Construct()). Columns: voxel ID, then its fields
    /// (detector type sector cassette plane strip wire), then x y z; type is 0.
    void Write(const std::string& file_path,
               const std::vector<MantelVoxelRecord>& records) const;

  private:
    const char* format_;
};

#endif
