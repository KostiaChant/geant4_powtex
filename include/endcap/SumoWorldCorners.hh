//******************************************************************************
// SumoWorldCorners.hh
//
// The 8 world-frame sensitive-volume corners of one SUMO module, computed from
// the workbook values in include/endcap/SumoWorkbookData.hh (generated).
//******************************************************************************
#ifndef SumoWorldCorners_h
#define SumoWorldCorners_h 1

#include "G4ThreeVector.hh"
#include "globals.hh"

#include <array>

/// World-frame corners (beam=z, up=y) of the SUMO module with type index `typeIndex`
/// (0..4 → SUMO1..5) in the phi=0 forward reference sector, with units applied. Corner order
/// VIL,VIR,VAL,VAR,HIL,HIR,HAL,HAR, i.e. index = is*4 + iw*2 + ip for
/// (is,iw,ip) = (strip V/H, wire I/A, plane L/R).
///
/// world = Ry(+90°)·Rx(−90°) · (origin + R · local), where R is the workbook's SUMO module
/// matrix (columns = unit vectors from the origin to Xs, Ys, Zs) made orthonormal by
/// CLHEP's rectify(). The axis points carry only 3 decimals, so that matrix is off
/// orthonormal by up to 1e-3; R keeps the local corner shape exactly.
std::array<G4ThreeVector, 8> SumoWorldCorners(G4int typeIndex);

#endif
