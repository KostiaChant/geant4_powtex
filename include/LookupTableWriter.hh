//******************************************************************************
// LookupTableWriter.hh
//
// Writes the voxel lookup tables used by the analysis scripts. The Mantle and
// the endcaps write the same columns, so ReadLookupTables.C reads both files
// into one tree.
//******************************************************************************
#ifndef LookupTableWriter_h
#define LookupTableWriter_h 1

#include "globals.hh"

#include <string>
#include <vector>

/// One lookup-table row: a gas-voxel centre in world coordinates.
///
/// Filled by MantleDetectorBuilder and EndcapDetectorBuilder from the same transforms
/// they place the voxels with, so a row cannot describe a place where no volume was put.
/// The writer only formats; it does no geometry.
struct VoxelRecord
{
  G4int detector;  ///< detector id (PowtexDetectorIds::kMantle, kEndcapFrontal, kEndcapRear)
  G4int type;      ///< PowtexDetectorIds::kMantleType (0) for the Mantle, SUMO module type 1..5
  G4int sector;    ///< absolute sector, independent of the build window: Mantle module
                   ///< 0..no_modulesM-1, endcap phi sector 0..n_sectors-1
  G4int cassette;  ///< Mantle segment 0..nM-1, endcap cassette within the SUMO module
  G4int plane;     ///< cathode side 0/1, as _P in the volume name
  G4int strip;     ///< strip, as _S in the volume name
  G4int wire;      ///< wire, as _W in the volume name
  G4double x;      ///< world x [mm]
  G4double y;      ///< world y [mm]
  G4double z;      ///< world z [mm]
};

/// Append one row per record to @p file_path. The file is cleared at startup in Powtex.cc
/// and before every geometry build in PowtexConstruction::Construct(); both endcaps append
/// to the same file. Columns: voxel ID, then its fields (detector type sector cassette
/// plane strip wire), then x y z [mm]. @p label names the table in console messages.
void WriteLookupTable(const std::string& file_path, const std::vector<VoxelRecord>& records,
                      const char* label);

#endif
