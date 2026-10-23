//******************************************************************************
// SumoEnvelopeData.hh  --  GENERATED FILE, DO NOT EDIT BY HAND.
//
// Regenerate with:  python python_helper_scripts/ods_to_envelope_header.py
// Source of truth:  data/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods
//
// The 8 sensitive-volume corners of each SUMO module type (SUMO1..5), in the
// Geant4/Mantid world frame (beam=z, up=y) for the phi=0 forward-endcap reference
// sector, units mm. Every voxel is an exact trilinear cell of these 8 corners.
//
// Read only by the Python checks (python_helper_scripts/read_headers.py); the
// simulation builds from SumoWorkbookData.hh. These corners use the workbook's
// module matrix as is (not orthonormal), so they differ from the built geometry by
// up to 0.19 mm (SUMO3).
//
// Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with
// (i,j,k) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = i*4 + j*2 + k.
//******************************************************************************
#ifndef SumoEnvelopeData_h
#define SumoEnvelopeData_h 1

namespace SumoEnvelopeData
{
  /// Cassettes per module type (SUMO1..5).
  constexpr int kSumoCassettes[5] = {2, 3, 4, 6, 8};

  /// Anode planes per module type (= 2 * cassettes).
  constexpr int kSumoNPlanes[5] = {4, 6, 8, 12, 16};

  /// [module][corner 0..7][x,y,z] in mm; corner order VIL,VIR,VAL,VAR,HIL,HIR,HAL,HAR.
  constexpr double kSumoCorners[5][8][3] = {
    {  // SUMO1
      {    -129.084636,       31.552644,      860.511884},  // VIL
      {    -132.278372,       10.829346,      864.186882},  // VIR
      {    -220.328009,       55.221852,      855.021869},  // VAL
      {    -227.520706,       15.373366,      862.074138},  // VAR
      {    -115.877866,       73.823481,     1113.218854},  // HIL
      {    -118.878213,       54.349183,     1116.672371},  // HIR
      {    -239.508776,      105.895075,     1105.779969},  // HAL
      {    -247.704227,       60.496056,     1113.814543},  // HAR
    },
    {  // SUMO2
      {    -232.675686,       60.107536,      866.475412},  // VIL
      {    -239.593698,       18.774487,      872.641438},  // VIR
      {    -326.255501,       82.149007,      848.949747},  // VAL
      {    -338.024703,       21.122840,      857.825950},  // VAR
      {    -251.520783,      112.586860,     1126.352092},  // HIL
      {    -259.522159,       64.778856,     1133.484099},  // HIR
      {    -379.072384,      142.630494,     1102.464080},  // HAL
      {    -393.469407,       67.974664,     1113.322812},  // HAR
    },
    {  // SUMO3
      {    -342.124747,       91.095980,      872.488767},  // VIL
      {    -354.713447,       27.016120,      882.961739},  // VIR
      {    -439.685656,      111.404095,      840.218558},  // VAL
      {    -458.111273,       27.072194,      853.471654},  // VAR
      {    -396.860384,      153.734366,     1138.794772},  // HIL
      {    -412.118162,       76.066087,     1151.488703},  // HIR
      {    -528.273510,      181.089936,     1095.327088},  // HAL
      {    -551.203016,       76.142060,     1111.820204},  // HAR
    },
    {  // SUMO4
      {    -462.317740,      123.024044,      872.670770},  // VIL
      {    -481.662048,       32.838923,      886.013449},  // VIR
      {    -561.276846,      140.948164,      825.069559},  // VAL
      {    -587.433365,       29.890620,      840.479248},  // VAR
      {    -556.373337,      197.704793,     1145.497764},  // HIL
      {    -580.213049,       86.566306,     1161.940008},  // HIR
      {    -689.750219,      221.862537,     1081.341033},  // HAL
      {    -722.549642,       82.598150,     1100.664727},  // HAR
    },
    {  // SUMO5
      {    -597.828137,      159.199700,      871.677866},  // VIL
      {    -625.108960,       41.861740,      887.800938},  // VIR
      {    -698.524300,      174.518430,      807.507996},  // VAL
      {    -733.087670,       36.728348,      824.936722},  // VAR
      {    -736.600854,      247.232669,     1152.295160},  // HIL
      {    -771.281108,       98.068537,     1172.791426},  // HIR
      {    -874.287113,      268.177939,     1064.553087},  // HAL
      {    -918.715609,       91.059844,     1086.956283},  // HAR
    },
  };
}  // namespace SumoEnvelopeData

#endif
