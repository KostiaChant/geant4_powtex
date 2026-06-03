//******************************************************************************
// PowtexConstruction.cc
//
// Top-level detector construction for Powtex.
//
// This file prepares the world volume, builds materials, and delegates
// component construction to dedicated builders.
//
// 1.00 IS, FRM2, 2013:  First version.
//******************************************************************************
#include "PowtexConstruction.hh"

#include "DetectorComponent.hh"
#include "mantel/MantelDetectorBuilder.hh"
#include "PowtexMaterialsCatalog.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4VisAttributes.hh"

#include <memory>
#include <vector>

PowtexConstruction::PowtexConstruction() : config_(), fMaterial(nullptr) {}

PowtexConstruction::PowtexConstruction(const PowtexDetectorConfig& config)
    : config_(config), fMaterial(nullptr)
{
}

PowtexConstruction::~PowtexConstruction() = default;

G4VPhysicalVolume* PowtexConstruction::Construct()
{
  // Visualization palette for geometry inspection runs.
  G4Colour white(1.0, 1.0, 1.0);
  G4Colour grey(0.5, 0.5, 0.5);
  G4Colour lgrey(.85, .85, .85);
  G4Colour red(1.0, 0.0, 0.0);
  G4Colour blue(0.0, 0.0, 1.0);
  G4Colour cyan(0.0, 1.0, 1.0);
  G4Colour magenta(1.0, 0.0, 1.0);
  G4Colour yellow(1.0, 1.0, 0.0);
  G4Colour orange(.75, .55, 0.0);
  G4Colour lblue(0.7, 0.77, 0.87); // light steel blue
  G4Colour lgreen(0.0, .75, 0.0);
  G4Colour green(0.0, 1.0, 0.0);
  G4Colour brown(0.7, 0.4, 0.1);
  G4Colour black(0.0, 0.0, 0.0);

  // Build all detector materials before creating logical volumes.
  PowtexMaterialsCatalog materials;
  materials.Build();

  // World volume that hosts all detector components.
  G4Box* solidWorld = new G4Box("World", 5. * m, 5.0 * m, 5. * m);

  G4LogicalVolume* logicWorld = new G4LogicalVolume(solidWorld, materials.World(), "World");
  G4VPhysicalVolume* physWorld = new G4PVPlacement(
      nullptr,
      G4ThreeVector(0.0, 0.0, 0.0),
      logicWorld,
      "World",
      nullptr,
      false,
      0);

  // Hide world box in visualization so only detector elements are visible.
  logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

  std::vector<std::unique_ptr<DetectorComponent>> components;

  if (config_.enable_mantel) {
    MantelVisualization mantel_vis{
        green,
        brown,
        cyan,
        black,
        brown,
        red,
        cyan,
    };

    components.emplace_back(
        std::make_unique<MantelDetectorBuilder>(config_.mantel, materials, mantel_vis));
  }

  for (const auto& component : components) {
    component->Construct(logicWorld);
  }

  // Return pointer to the master world physical volume.
  return physWorld;
}

int PowtexConstruction::GetNoSegments() const
{
  return config_.mantel.nM;
}
