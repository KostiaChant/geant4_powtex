//******************************************************************************
// MantelLookupTableWriter.cc
//******************************************************************************
#include "mantel/MantelLookupTableWriter.hh"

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
    // Columns: detID sector module*100+segment wire strip counter x y z
    fprintf(oFile, format_, r.detID, r.sector, 100 * r.module + r.segment, r.wire,
            r.strip, r.counter, r.x, r.y, r.z);
  }

  fclose(oFile);
  G4cout << "....Mantel lookup table written (" << records.size() << " voxels)." << G4endl;
}
