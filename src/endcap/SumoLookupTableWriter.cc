//******************************************************************************
// SumoLookupTableWriter.cc
//******************************************************************************
#include "endcap/SumoLookupTableWriter.hh"

#include "G4ios.hh"

#include <cstdio>

SumoLookupTableWriter::SumoLookupTableWriter(const char* format) : format_(format) {}

void SumoLookupTableWriter::Write(const std::string& file_path,
                                  const std::vector<SumoVoxelRecord>& records) const
{
  // Opened in append mode (both endcaps share one file); cleared at startup in
  // Powtex.cc and before every geometry rebuild in PowtexConstruction::Construct().
  FILE* oFile = fopen(file_path.c_str(), "a");
  if (oFile == nullptr) {
    G4cerr << "Failed to open SUMO lookup-table file: " << file_path.c_str() << G4endl;
    return;
  }

  for (const auto& r : records) {
    // Columns: detID sector module cassette wire strip counter x y z
    fprintf(oFile, format_, r.detID, r.sector, r.module, r.cassette, r.wire,
            r.strip, r.counter, r.x, r.y, r.z);
  }

  fclose(oFile);
  G4cout << "....SUMO lookup table written (" << records.size() << " voxels)." << G4endl;
}
