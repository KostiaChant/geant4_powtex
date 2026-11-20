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
  G4int wire;     ///< wire, 0..n_wiresM-1 (0 closest to the sample)
  G4int strip;    ///< segment strip, 0..n_stripsM-1
  G4int counter;  ///< gas bank (cathode side) 0/1, as _C in the volume name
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
