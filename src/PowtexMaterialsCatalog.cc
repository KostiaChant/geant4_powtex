//******************************************************************************
// PowtexMaterialsCatalog.cc
//******************************************************************************
#include "PowtexMaterialsCatalog.hh"

#include "DefineUserGas.hh"
#include "G4Element.hh"
#include "G4Material.hh"
#include "G4MaterialTable.hh"
#include "G4NistElementBuilder.hh"
#include "G4NistManager.hh"
#include "G4NistMaterialBuilder.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"

#include <vector>

PowtexMaterialsCatalog::PowtexMaterialsCatalog() = default;

void PowtexMaterialsCatalog::Build()
{
  if (built_) {
    return;
  }

  // Central Geant4 material/element factory.
  G4NistManager* man = G4NistManager::Instance();

  // Frequently used reference materials from the NIST database.
  G4Material* matAl = man->FindOrBuildMaterial("G4_Al");
  G4Material* matCu = man->FindOrBuildMaterial("G4_Cu");
  G4Material* lab_air = man->FindOrBuildMaterial("G4_AIR");
  G4Material* natB4C = man->FindOrBuildMaterial("G4_BORON_CARBIDE");

  // Nominal operating conditions for gas definitions.
  G4double temperature = 293 * kelvin; // room temperature
  G4double pressure = 1.0 * atmosphere;

  // Define enriched boron isotope composition for custom converter material.
  // Check if isotopes already exist before creating
  G4Isotope* B_10 = G4Isotope::GetIsotope("10B");
  if (B_10 == nullptr) {
    B_10 = new G4Isotope("10B", 5, 10, 10.0129 * g / mole);
  }
  G4Isotope* B_11 = G4Isotope::GetIsotope("11B");
  if (B_11 == nullptr) {
    B_11 = new G4Isotope("11B", 5, 11, 11.0093 * g / mole);
  }

  // Custom elements: reuse if already registered.
  G4Element* boron = G4Element::GetElement("EnrichedBoron");
  if (boron == nullptr) {
    boron = new G4Element("EnrichedBoron", "B", 2);
    boron->AddIsotope(B_10, 98. * perCent);
    boron->AddIsotope(B_11, 2. * perCent);
  }

  // Pure 10B material is kept as an optional study target.
  G4Element* rB10 = G4Element::GetElement("pure 10B");
  if (rB10 == nullptr) {
    rB10 = new G4Element("pure 10B", "rB10", 1);
    rB10->AddIsotope(B_10, 100. * perCent);
  }

  // Custom materials: reuse if already in G4MaterialTable.
  G4Material* matB10 = G4Material::GetMaterial("rB10");
  if (matB10 == nullptr) {
    matB10 = new G4Material("rB10", 2.34 * g / cm3, 1);
    matB10->AddElement(rB10, 1);
  }

  // Boron carbide built from enriched boron + carbon.
  G4Material* B4C = G4Material::GetMaterial("BoronCarbide");
  if (B4C == nullptr) {
    B4C = new G4Material("BoronCarbide", 2.34 * g / cm3, 2);
    B4C->AddElement(boron, 77. * perCent); // 4 atoms x Z=5 + 1 atom x Z=6 = 100%
    B4C->AddElement(man->FindOrBuildElement("C"), 23. * perCent);
  }

  // Default world material (high vacuum).
  G4Material* Vacuum = G4Material::GetMaterial("Galactic");
  if (Vacuum == nullptr) {
    Vacuum = new G4Material("Galactic", 1, 1.01 * g / mole, 1.e-25 * g / cm3,
                            kStateGas, 2.73 * kelvin, 3.e-18 * pascal);
  }

  // Candidate aluminum alloys for detector mechanics.
  // Al5083 composition from www.aalco.co.uk
  G4Material* Al5083 = G4Material::GetMaterial("Al5083");
  if (Al5083 == nullptr) {
    Al5083 = new G4Material("Al5083", 2.65 * g / cm3, 3);
    Al5083->AddElement(man->FindOrBuildElement("Mn"), 0.004);
    Al5083->AddElement(man->FindOrBuildElement("Mg"), 0.04);
    Al5083->AddElement(man->FindOrBuildElement("Al"), 0.956);
  }

  // Al 4046 from http://www.matweb.com
  G4Material* Al4046 = G4Material::GetMaterial("Al4046");
  if (Al4046 == nullptr) {
    Al4046 = new G4Material("Al4046", 2.66 * g / cm3, 3);
    Al4046->AddElement(man->FindOrBuildElement("Al"), 0.897);
    Al4046->AddElement(man->FindOrBuildElement("Si"), 0.1);
    Al4046->AddElement(man->FindOrBuildElement("Mg"), 0.003);
  }

  // Al 6061T6 from http://www.matweb.com
  G4Material* Al6061T6 = G4Material::GetMaterial("Al6061T6");
  if (Al6061T6 == nullptr) {
    Al6061T6 = new G4Material("Al6061T6", 2.70 * g / cm3, 4);
    Al6061T6->AddElement(man->FindOrBuildElement("Al"), 0.975);
    Al6061T6->AddElement(man->FindOrBuildElement("Si"), 0.008);
    Al6061T6->AddElement(man->FindOrBuildElement("Mg"), 0.01);
    Al6061T6->AddElement(man->FindOrBuildElement("Fe"), 0.007);
  }

  // Gas-mixture helper for B-lined detector counting gases.
  DefineUserGas uGas;

  // Case 1: counting gas from NIST components (example: Ar/CO2 80/20 by mass).
  std::vector<G4Material*> matNames;
  std::vector<G4double> massFraction;

  matNames.push_back(man->FindOrBuildMaterial("G4_Ar"));
  massFraction.push_back(0.8);
  matNames.push_back(man->FindOrBuildMaterial("G4_CARBON_DIOXIDE"));
  massFraction.push_back(0.2);

  // Effective material properties for the mixed counting gas.
  G4double den = uGas.GetUserGasDensity(matNames, massFraction);
  G4double aeff = uGas.GetUserGasAeff(matNames, massFraction);
  G4double zeff = uGas.GetUserGasZeff(matNames, massFraction);

  G4Material* ArCO2 = G4Material::GetMaterial("Ar_CO2");
  if (ArCO2 == nullptr) {
    ArCO2 = new G4Material("Ar_CO2", zeff, aeff * g / mole,
                           den * g / cm3, kStateGas, temperature, pressure);
  }

  // Case 2: counting gas built directly from elements (example: CF4).
  std::vector<G4int> nbAtoms;
  std::vector<G4Element*> elNames;

  elNames.push_back(man->FindOrBuildElement("C"));
  nbAtoms.push_back(1);
  elNames.push_back(man->FindOrBuildElement("F"));
  nbAtoms.push_back(4);

  G4Material* CF4 = G4Material::GetMaterial("lab_CF4");
  if (CF4 == nullptr) {
    CF4 = uGas.ConstructUserGas("lab_CF4", elNames, nbAtoms, temperature, pressure);
  }

  // Preserve optional material variants for quick detector studies.
  (void)matAl;
  (void)matCu;
  (void)lab_air;
  (void)matB10;
  (void)Al4046;
  (void)Al6061T6;
  (void)CF4;

  // Default material assignments used by detector construction.
  world_mat_ = Vacuum;
  haube_mat_ = Al5083;
  gas_mat_ = ArCO2;
  conv_mat_ = B4C;
  nconv_mat_ = natB4C;

  built_ = true;
}

G4Material* PowtexMaterialsCatalog::Gas() const
{
  return gas_mat_;
}

G4Material* PowtexMaterialsCatalog::Haube() const
{
  return haube_mat_;
}

G4Material* PowtexMaterialsCatalog::Converter() const
{
  return conv_mat_;
}

G4Material* PowtexMaterialsCatalog::NonConverter() const
{
  return nconv_mat_;
}

G4Material* PowtexMaterialsCatalog::World() const
{
  return world_mat_;
}
