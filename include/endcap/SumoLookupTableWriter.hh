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
  G4int detID;     ///< detector-type id (8 = forward endcap, 9 = rear)
  G4int sector;    ///< phi sector 1..24
  G4int module;    ///< SUMO module type 1..5
  G4int cassette;  ///< cassette index within the module (0-based)
  G4int wire;      ///< wire index a (0..15)
  G4int strip;     ///< strip index S (0..15)
  G4int counter;   ///< cathode side (0/1)
  G4double x;      ///< world x [mm]
  G4double y;      ///< world y [mm]
  G4double z;      ///< world z [mm]
};

/// Helper that writes accumulated SUMO voxel centres in the legacy column style.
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
