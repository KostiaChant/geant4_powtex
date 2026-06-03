//******************************************************************************
// MantelLookupTableWriter.cc
//******************************************************************************
#include "mantel/MantelLookupTableWriter.hh"

#include "G4ios.hh"

#include <cmath>
#include <cstdio>

MantelLookupTableWriter::MantelLookupTableWriter(const char* format) : format_(format) {}

void MantelLookupTableWriter::Write(const std::string& file_path,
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
                                    G4double voxelYd) const
{
  // File opened in append format because it expected to be cleaned up externally in Powtex.cc
  FILE* oFile = fopen(file_path.c_str(), "a");
  if (oFile == nullptr) {
    G4cerr << "Failed to open lookup-table file: " << file_path.c_str() << G4endl;
    return;
  }

  const G4double module_angle = n_segments * st_angle;

  // Quadrant 1: top-left voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_c;
          G4double sz = voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, format_, 7, 1, 100 * md + i, j, k, 1, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the top left voxel info done!" << G4endl;

  // Quadrant 2: top-right voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (-voxelYYM[j] * 0.25 - 0 * voxelYu) * segZ_c;
          G4double sz = -voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, format_, 7, 1, 100 * md + i, j, k, 2, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the top right voxel info done!" << G4endl;

  // Quadrant 3: bottom-left voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_c;
          G4double sz = voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, format_, 7, 1, 100 * md + i, j, k, 3, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the bottom left voxel info done!" << G4endl;

  // Quadrant 4: bottom-right voxels.
  for (G4int md = 1; md <= no_modules; md++) {
    G4double angM = -(md - 1) * module_angle + init_angle;
    G4double mZ_s = sin(angM * M_PI / 180);
    G4double mZ_c = cos(angM * M_PI / 180);

    for (G4int i = 1; i <= n_segments; i++) {
      G4double ang = (i - 1) * st_angle - tilt_theta;
      G4double segZ_s = sin(ang * M_PI / 180);
      G4double segZ_c = cos(ang * M_PI / 180);

      for (G4int j = 1; j <= n_wires; j++) {
        for (G4int k = 1; k <= n_strips / 2; k++) {
          G4double sx = segX[i] + voxelXXM[j] * segZ_c - (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_s;
          G4double sy = segY[i] + voxelXXM[j] * segZ_s + (voxelYYM[j] * 0.25 - 0 * voxelYd) * segZ_c;
          G4double sz = -voxelZZM[k][j];

          G4double vx = sx * mZ_c - sy * mZ_s;
          G4double vy = sx * mZ_s + sy * mZ_c;
          G4double vz = sz;

          fprintf(oFile, format_, 7, 1, 100 * md + i, j, k, 4, vx, vy, vz);
        }
      }
    }
  }

  G4cout << "....writing out the bottom right voxel info done!" << G4endl;

  fclose(oFile);
}
