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

/// Helper responsible for writing the Mantel lookup table in the legacy format.
class MantelLookupTableWriter
{
  public:
    explicit MantelLookupTableWriter(const char* format);

    void Write(const std::string& file_path,
               G4int no_modules,
               G4int n_segments,
               G4int n_wires,
               G4int n_strips,
               G4double st_angle,
               G4double tilt_theta,
               G4double init_angle,
               const std::vector<G4double>& segX,
               const std::vector<G4double>& segY,
               const std::vector<G4double>& voxelXXM,
               const std::vector<G4double>& voxelYYM,
               const std::vector<std::vector<G4double>>& voxelZZM,
               G4double voxelYu,
               G4double voxelYd) const;

  private:
    const char* format_;
};

#endif
