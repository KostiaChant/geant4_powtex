//******************************************************************************
// MantelLookupTableWriter.cc
//******************************************************************************
#include "mantel/MantelLookupTableWriter.hh"

#include "PowtexShared.hh"

#include "G4ios.hh"

#include <cstdio>

MantelLookupTableWriter::MantelLookupTableWriter(const char* format) : format_(format) {}

void MantelLookupTableWriter::Write(const std::string& file_path,
                                    const std::vector<MantelVoxelRecord>& records) const
{
  // File opened in append format because it expected to be cleaned up externally in Powtex.cc
  FILE* oFile = fopen(file_path.c_str(), "a");
  if (oFile == nullptr) {
    G4cerr << "Failed to open lookup-table file: " << file_path.c_str() << G4endl;
    return;
  }

  for (const auto& r : records) {
    // Columns: id detector type sector cassette plane strip wire x y z
    const G4int type = PowtexDetectorIds::kMantelType;
    const long long id = PowtexDetectorIds::VoxelId(r.detector, type, r.sector, r.cassette,
                                                    r.plane, r.strip, r.wire);
    fprintf(oFile, format_, id, r.detector, type, r.sector, r.cassette, r.plane, r.strip,
            r.wire, r.x, r.y, r.z);
  }

  fclose(oFile);
  G4cout << "....Mantel lookup table written (" << records.size() << " voxels)." << G4endl;
}
