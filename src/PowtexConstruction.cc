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
#include "endcap/EndcapDetectorBuilder.hh"
#include "PowtexDetectorMessenger.hh"
#include "PowtexMaterialsCatalog.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4VisAttributes.hh"

#include <cstdio>
#include <cstdlib>
#include <memory>
#include <vector>

PowtexConstruction::PowtexConstruction() : config_(), fMaterial(nullptr)
{
  messenger_ = std::make_unique<PowtexDetectorMessenger>(this);
}

PowtexConstruction::PowtexConstruction(const PowtexDetectorConfig& config)
    : config_(config), fMaterial(nullptr)
{
  messenger_ = std::make_unique<PowtexDetectorMessenger>(this);
}

PowtexConstruction::~PowtexConstruction() = default;

G4VPhysicalVolume* PowtexConstruction::Construct()
{
  // Lookup tables are appended to by the builders; clear them here so a
  // geometry rebuild (e.g. after /powtex/detector/enableEndcap) starts fresh
  // and does not duplicate rows.  Powtex.cc also clears them at startup.
  std::remove(PowtexDetectorIds::kMantelLookupTableFile.c_str());
  std::remove(PowtexDetectorIds::kSumoLookupTableFile.c_str());
  // Same for the optional endcap solid dump (see EndcapDetectorBuilder), so it
  // always holds exactly the last geometry build.
  if (const char* dumpPath = std::getenv("POWTEX_DUMP_SOLIDS")) std::remove(dumpPath);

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

  // Colour palette used by the builders below for visualization, matched to the
  // POWTEX CAD figure (kammer_mit_wechsler-1.jpg). B4C has the same colour in
  // both detectors. The renderer shades by scaling R, G, B together (up to ~5x), so
  // colours that differ only in lightness merge: the two haube greens therefore differ
  // in hue (Mantel warm yellow-green, endcaps cool sea green, 64 deg apart).
  G4Colour shield_blue(0.12, 0.41, 0.76);        // boron shielding, Mantel outer face
  G4Colour haube_green_mantel(0.58, 0.84, 0.45); // aluminium haube, Mantel — yellow-green
  G4Colour converter_bronze(0.66, 0.45, 0.22);   // B4C converter, both detectors
  G4Colour haube_green_endcap(0.23, 0.61, 0.37); // aluminium haube, endcaps — sea green
  G4Colour cathode_bone(0.86, 0.86, 0.83);       // aluminium cathode substrate, endcap
  // Gas voxels; only visible when density culling is off (detail views).
  G4Colour gas_sage(0.44, 0.58, 0.48);
  G4Colour gas_slate(0.42, 0.51, 0.63);
  G4Colour gas_wheat(0.76, 0.68, 0.50);
  G4Colour gas_mauve(0.52, 0.40, 0.52);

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
    // gas_top_left, gas_bottom_left, gas_top_right, gas_bottom_right,
    // haube, converter, shield
    MantelVisualization mantel_vis{
        gas_sage,
        gas_wheat,
        gas_slate,
        gas_mauve,
        haube_green_mantel,
        converter_bronze,
        shield_blue,
    };

    components.emplace_back(
        std::make_unique<MantelDetectorBuilder>(config_.mantel, materials, mantel_vis));
  }

  if (config_.enable_frontal_endcap || config_.enable_rear_endcap) {
    // gas_side0, gas_side1, haube, converter, cathode
    EndcapVisualization endcap_vis{gas_sage, gas_slate, haube_green_endcap,
                                   converter_bronze, cathode_bone};

    if (config_.enable_frontal_endcap) {
      components.emplace_back(std::make_unique<EndcapDetectorBuilder>(
          config_.sumo, materials, EndcapDetectorBuilder::Side::kFrontal, endcap_vis));
    }
    if (config_.enable_rear_endcap) {
      components.emplace_back(std::make_unique<EndcapDetectorBuilder>(
          config_.sumo, materials, EndcapDetectorBuilder::Side::kRear, endcap_vis));
    }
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

int PowtexConstruction::GetMantelModuleFirst() const
{
  return config_.mantel.module_first;
}

int PowtexConstruction::GetEndcapSectorFirst(EndcapDetectorBuilder::Side side) const
{
  return side == EndcapDetectorBuilder::Side::kRear ? config_.sumo.sector_first_rear
                                                    : config_.sumo.sector_first_frontal;
}

void PowtexConstruction::SetEndcapsEnabled(G4bool frontal, G4bool rear)
{
  if (frontal == config_.enable_frontal_endcap && rear == config_.enable_rear_endcap) {
    return;  // already in the requested state — keep the built geometry
  }

  config_.enable_frontal_endcap = frontal;
  config_.enable_rear_endcap = rear;

  // The geometry is already built when this runs (Powtex.cc initializes before
  // executing the macro).  ReinitializeGeometry(true) destroys it and re-runs
  // Construct() on the next /run/beamOn; GeometryHasBeenModified() alone would
  // only re-voxelize and not add/remove the endcaps.
  G4RunManager::GetRunManager()->ReinitializeGeometry(true);
}
