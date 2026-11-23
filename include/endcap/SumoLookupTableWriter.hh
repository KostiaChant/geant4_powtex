//******************************************************************************
// SumoLookupTableWriter.hh
//
// Writes the SUMO endcap voxel lookup table used by the analysis scripts,
// analogous to MantelLookupTableWriter / MantelLookupTablePowtex.txt.
//******************************************************************************
#ifndef SumoLookupTableWriter_h
#define SumoLookupTableWriter_h 1

#include "globals.hh"

#include <string>
#include <vector>

/// One lookup-table row: a SUMO gas-voxel centre in world coordinates.
struct SumoVoxelRecord
{
  G4int detector;  ///< detector id (8 = frontal endcap, 9 = rear)
  G4int type;      ///< SUMO type 1..5
  G4int sector;    ///< phi sector 0..n_sectors-1
  G4int cassette;  ///< cassette index within the SUMO type (0-based)
  G4int plane;     ///< cathode side (0/1)
  G4int strip;     ///< strip index S (0..15)
  G4int wire;      ///< wire index W (0..15)
  G4double x;      ///< world x [mm]
  G4double y;      ///< world y [mm]
  G4double z;      ///< world z [mm]
};

/// Helper that writes accumulated SUMO voxel centres. Columns: voxel ID, then its fields
/// (detector type sector cassette plane strip wire), then x y z.
class SumoLookupTableWriter
{
  public:
    explicit SumoLookupTableWriter(const char* format);

    /// Append all records to @p file_path (cleared before each geometry build
    /// in PowtexConstruction::Construct()).
    void Write(const std::string& file_path,
               const std::vector<SumoVoxelRecord>& records) const;

  private:
    const char* format_;
};

#endif
