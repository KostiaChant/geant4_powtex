//******************************************************************************
// SumoWorldCorners.cc
//******************************************************************************
#include "endcap/SumoWorldCorners.hh"

#include "endcap/SumoWorkbookData.hh"

#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"

namespace {
G4ThreeVector PointMm(const double (&p)[3])
{
  return G4ThreeVector(p[0] * mm, p[1] * mm, p[2] * mm);
}

// The matrix with columns x, y, z, made orthonormal by CLHEP's rectify()
G4RotationMatrix RectifiedRotation(const G4ThreeVector& x, const G4ThreeVector& y,
                                   const G4ThreeVector& z)
{
  // HepRep3x3 is row-major, so each column is one SUMO module axis. This constructor does not
  // check orthonormality
  G4RotationMatrix rotation(CLHEP::HepRep3x3(x.x(), y.x(), z.x(),
                                             x.y(), y.y(), z.y(),
                                             x.z(), y.z(), z.z()));
  // Fix any non-orthonormality due to rounding errors
  rotation.rectify();
  return rotation;
}
}  // namespace

std::array<G4ThreeVector, 8> SumoWorldCorners(G4int typeIndex)
{
  using namespace SumoWorkbookData;
  const G4ThreeVector origin = PointMm(kSumoOrigin[typeIndex]);
  const G4RotationMatrix sumo_type_to_cdt =
    RectifiedRotation((PointMm(kSumoAxisPoints[typeIndex][0]) - origin).unit(),
                      (PointMm(kSumoAxisPoints[typeIndex][1]) - origin).unit(),
                      (PointMm(kSumoAxisPoints[typeIndex][2]) - origin).unit());

  // CDT frame (beam=x) -> Geant4 world (beam=z): Ry(+90°)·Rx(−90°), i.e. CDT x -> −z,
  // y -> −x, z -> +y. 
  G4RotationMatrix cdt_to_world;
  cdt_to_world.rotateX(-90. * deg);
  cdt_to_world.rotateY(90. * deg);

  std::array<G4ThreeVector, 8> corners;
  for (G4int c = 0; c < 8; ++c)
    corners[c] = cdt_to_world *
                 (origin + sumo_type_to_cdt * PointMm(kSumoLocalCorners[typeIndex][c]));
  return corners;
}
