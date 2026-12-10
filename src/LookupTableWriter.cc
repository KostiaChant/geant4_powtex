//******************************************************************************
// LookupTableWriter.cc
//******************************************************************************
#include "LookupTableWriter.hh"

#include "PowtexShared.hh"

#include "G4ios.hh"

#include <cstdio>

void WriteLookupTable(const std::string& file_path, const std::vector<VoxelRecord>& records,
                      const char* label)
{
  FILE* oFile = fopen(file_path.c_str(), "a");
  if (oFile == nullptr) {
    G4cerr << "Failed to open " << label << " lookup-table file: " << file_path << G4endl;
    return;
  }

  for (const auto& r : records) {
    // Columns: id detector type sector cassette plane strip wire x y z
    const long long id = PowtexDetectorIds::VoxelId(r.detector, r.type, r.sector, r.cassette,
                                                    r.plane, r.strip, r.wire);
    fprintf(oFile, "%11lld  %1d  %1d  %2d  %1d  %1d  %3d  %2d   %9.3f  %9.3f  %9.3f\n", id,
            r.detector, r.type, r.sector, r.cassette, r.plane, r.strip, r.wire, r.x, r.y, r.z);
  }

  fclose(oFile);
  G4cout << "...." << label << " lookup table written (" << records.size() << " voxels)."
         << G4endl;
}
