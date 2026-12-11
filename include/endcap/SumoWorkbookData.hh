//******************************************************************************
// SumoWorkbookData.hh  --  GENERATED FILE, DO NOT EDIT BY HAND.
//
// Regenerate with:  python python_helper_scripts/ods_to_workbook_header.py
// Source of truth:  data/POWTEX SUMOx - Voxelpositionen - Rev 16Sep2026.ods
//
// Workbook values from which each SUMO module type (SUMO1..5) is built, copied
// unchanged from the Main sheet (in mm). SumoWorldCorners.cc turns them into
// the 8 world-frame sensitive-volume corners:
//   world = Ry(+90 deg) * Rx(-90 deg) * (origin + R * local),
// with R the matrix whose columns are the unit vectors from the origin to Xs, Ys,
// Zs, made orthonormal by CLHEP's rectify() (the axis points carry only 3 decimals,
// so that matrix is not exactly orthonormal).
// Ry(+90 deg) * Rx(-90 deg) only changes the coordinate frame: the workbook (CDT)
// frame has the beam along x and z up, the Geant4 world has the beam along z and
// y up. It maps CDT as x -> -z, y -> -x, z -> +y (Rx is applied first).
//
// Origin and axis points are in the CDT frame (beam=x); local corners in the
// SUMO module frame. Corner index 0..7 = [VIL, VIR, VAL, VAR, HIL, HIR, HAL, HAR]; with
// (is,iw,ip) = (strip V/H, wire I/A, plane L/R) in {0,1}, index = is*4 + iw*2 + ip.
// The Main sheet lists them in another order; each row names its Main row.
//******************************************************************************
#ifndef SumoWorkbookData_h
#define SumoWorkbookData_h 1

namespace SumoWorkbookData
{
  /// Cassettes per SUMO module type (SUMO1..5).
  constexpr int kSumoCassettes[5] = {2, 3, 4, 6, 8};

  /// Anode planes per SUMO module type (= 2 * cassettes).
  constexpr int kSumoNPlanes[5] = {4, 6, 8, 12, 16};

  /// [type][x,y,z]: SUMO module origin (Ortsvektor), CDT frame.
  constexpr double kSumoOrigin[5][3] = {
    {  -1186.191,     181.457,       86.86},  // SUMO1, Main row 74
    {  -1162.773,     327.451,      104.59},  // SUMO2, Main row 75
    {  -1166.702,     484.268,     130.937},  // SUMO3, Main row 76
    {  -1162.594,     654.859,     156.941},  // SUMO4, Main row 77
    {  -1156.699,      847.76,      186.48},  // SUMO5, Main row 78
  };

  /// [type][Xs,Ys,Zs][x,y,z]: a point on each SUMO module axis, CDT frame.
  constexpr double kSumoAxisPoints[5][3][3] = {
    {  // SUMO1
      {  -1187.739,     182.945,       78.12},  // Xs, Main row 81
      {  -1185.811,     190.332,      88.304},  // Ys, Main row 82
      {  -1177.333,     181.336,      85.271},  // Zs, Main row 83
    },
    {  // SUMO2
      {  -1164.104,     328.797,      95.792},  // Xs, Main row 90
      {  -1161.289,     336.257,     105.713},  // Ys, Main row 91
      {  -1153.996,     326.167,     103.066},  // Zs, Main row 92
    },
    {  // SUMO3
      {  -1182.024,     497.916,      43.384},  // Xs, Main row 99
      {  -1140.364,     569.862,     139.759},  // Ys, Main row 100
      {  -1082.016,     460.095,     112.434},  // Zs, Main row 101
    },
    {  // SUMO4
      {   -1164.29,     656.365,     147.201},  // Xs, Main row 108
      {  -1158.459,     663.938,     157.625},  // Ys, Main row 109
      {  -1153.648,     650.948,     154.778},  // Zs, Main row 110
    },
    {  // SUMO5
      {  -1157.835,     849.871,     177.805},  // Xs, Main row 117
      {  -1151.894,     855.276,     187.679},  // Ys, Main row 118
      {  -1149.174,     843.281,     184.404},  // Zs, Main row 119
    },
  };

  /// [type][corner 0..7][x,y,z]: sensitive-volume corners, SUMO module frame.
  constexpr double kSumoLocalCorners[5][8][3] = {
    {  // SUMO1
      {     -10.95,      -46.76,       331.0},  // VIL, Main row 81
      {     10.335,      -47.09,       331.0},  // VIR, Main row 85
      {    -19.791,      47.248,       331.0},  // VAL, Main row 83
      {     21.309,      47.651,       331.0},  // VAR, Main row 87
      {    -10.732,     -63.679,        75.0},  // HIL, Main row 82
      {       9.27,      -63.99,        75.0},  // HIR, Main row 86
      {    -22.712,      63.698,        75.0},  // HAL, Main row 84
      {     24.113,      64.158,        75.0},  // HAR, Main row 88
    },
    {  // SUMO2
      {    -14.503,      -49.45,       310.0},  // VIL, Main row 90
      {     27.852,     -48.854,       310.0},  // VIR, Main row 94
      {    -24.644,      47.747,       310.0},  // VAL, Main row 92
      {      38.09,      50.186,       310.0},  // VAR, Main row 96
      {    -24.562,     -67.291,        45.0},  // HIL, Main row 91
      {     24.428,     -66.602,        45.0},  // HIR, Main row 95
      {    -38.385,      65.191,        45.0},  // HAL, Main row 93
      {      38.36,      68.174,        45.0},  // HAR, Main row 97
    },
    {  // SUMO3
      {    -32.665,     -52.955,       323.2},  // VIL, Main row 99
      {     33.422,     -50.265,       323.2},  // VIR, Main row 103
      {    -43.029,      51.268,       323.2},  // VAL, Main row 101
      {     44.138,      56.731,       323.2},  // VAR, Main row 105
      {    -40.245,     -72.765,        45.0},  // HIL, Main row 100
      {     39.856,     -69.505,        45.0},  // HIR, Main row 104
      {    -54.206,      67.622,        45.0},  // HAL, Main row 102
      {      54.27,       74.42,        45.0},  // HAR, Main row 106
    },
    {  // SUMO4
      {    -45.149,     -57.262,       342.0},  // VIL, Main row 108
      {     47.862,     -51.383,       342.0},  // VIR, Main row 112
      {    -55.774,      53.495,       342.0},  // VAL, Main row 110
      {     58.942,      63.277,       342.0},  // VAR, Main row 114
      {    -57.436,     -79.563,        45.0},  // HIL, Main row 109
      {     57.185,     -72.317,        45.0},  // HIR, Main row 113
      {    -71.756,      69.715,        45.0},  // HAL, Main row 111
      {     72.096,      81.981,        45.0},  // HAR, Main row 115
    },
    {  // SUMO5
      {    -68.324,     -60.194,       369.0},  // VIL, Main row 117
      {     53.209,     -61.661,       369.0},  // VIR, Main row 121
      {     -67.58,      60.187,       369.0},  // VAL, Main row 119
      {     75.539,      61.378,       369.0},  // VAR, Main row 123
      {    -85.183,     -82.373,        45.0},  // HIL, Main row 118
      {     69.314,     -84.238,        45.0},  // HIR, Main row 122
      {    -84.165,      82.229,        45.0},  // HAL, Main row 120
      {     99.803,       83.76,        45.0},  // HAR, Main row 124
    },
  };
}  // namespace SumoWorkbookData

#endif
