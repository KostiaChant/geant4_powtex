//******************************************************************************
// PowtexShared.hh
//
// Detector ids, volume-name tags, output paths and the voxel ID, shared by the
// Geant4 code (through DetectorConfig.hh) and the ROOT macros in analysis/.
// Plain C++ only (no Geant4 types), so that ROOT can include it.
// Numbering conventions: docs/voxel_numbering.md.
//******************************************************************************
#ifndef PowtexShared_h
#define PowtexShared_h 1

#include <string>

namespace PowtexDetectorIds
{
  constexpr int kMantle        = 7;
  constexpr int kEndcapFrontal = 8;
  constexpr int kEndcapRear    = 9;

  /// Short tags in volume names.
  constexpr const char* kMantleTag        = "MA";
  constexpr const char* kEndcapFrontalTag = "EF";
  constexpr const char* kEndcapRearTag    = "ER";

  /// Full names in detections.csv.
  inline const char* DetectorName(int detector)
  {
    switch (detector) {
      case kMantle:        return "mantle";
      case kEndcapFrontal: return "endcap_front";
      case kEndcapRear:    return "endcap_rear";
      default:             return "unknown";
    }
  }

  /// The type field of a Mantle voxel; endcap voxels carry their SUMO module's type 1..5.
  constexpr int kMantleType = 0;

  /// 11-digit voxel ID: D T SE C P STR WI (digits per field: 1 1 2 1 1 3 2):
  /// detector, type, sector, cassette, plane (cathode side), strip, wire.
  constexpr long long VoxelId(int detector, int type, int sector, int cassette, int plane,
                              int strip, int wire)
  {
    return ((((((detector * 10LL + type) * 100 + sector) * 10 + cassette) * 10 + plane)
             * 1000 + strip) * 100) + wire;
  }

  inline const std::string kIntermediateDir = "data/intermediate_files";
  inline const std::string kHitsFile = kIntermediateDir + "/myfile_info.txt";
  inline const std::string kMantleLookupTableFile =
      kIntermediateDir + "/MantleLookupTablePowtex.txt";
  inline const std::string kSumoLookupTableFile =
      kIntermediateDir + "/SumoLookupTablePowtex.txt";
}

#endif
