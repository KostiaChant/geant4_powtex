//******************************************************************************
// analysis_powtex.C
//
// Computes the scattering quantities of every detected neutron in powtex_ev
// (data/output/powtex.root, from CreatePowtexTree.C) and writes two trees with
// one entry per detection, in the same order, so they can be paired as friend trees:
//   powtex_new      (into powtex.root)          from the simulated hit position
//   powtex_new_cal  (data/output/powtex_new_cal.root)  from the centre of the hit voxel,
//                   found by its voxel ID in powtex_lookup.root (ReadLookupTables.C)
// Usage, from the project root: root -l -q 'analysis/analysis_powtex.C()'
//******************************************************************************
#include "TFile.h"
#include "TMath.h"
#include "TRandom.h"
#include "TSystem.h"
#include "TTree.h"

#include <cmath>
#include <iostream>

#include "AnalysisHelpers.h"
#include "const_for_POWTEX.h"

namespace
{
// Relative energy resolution (FWHM / energy) of the deposited-energy smearing, and the ratio
// FWHM / sigma of a Gaussian.
constexpr double kEnergyResolutionFwhm = 0.10;
const double kFwhmOverSigma = 2. * std::sqrt(2. * std::log(2.));

struct Scattering
{
  double distance;  // distance from the sample (origin) to the point, mm
  double twotheta;  // angle between the beam axis (+z) and the sample-to-point line, degrees
  double phi;       // azimuthal angle about the beam axis, degrees, -180..180: 0 along +x,
                    // 90 along +y, i.e. counter-clockwise seen looking back along the beam (-z)
  double lambda;    // wavelength from the time of flight over source-sample-point, angstrom
  float dSpacing;   // Bragg's law: lambda / (2 sin(twotheta / 2)), angstrom
};

// Scattering quantities of a neutron detected at (x, y, z) in mm, at time of flight tofNs
// in ns counted from the VITESS time zero (flight path kSourceToSampleDistance to the sample,
// then distance).
Scattering ComputeScattering(double x, double y, double z, ULong64_t tofNs)
{
  Scattering s;
  s.distance = std::sqrt(x * x + y * y + z * z);
  s.twotheta = std::acos(z / s.distance) * TMath::RadToDeg();
  s.phi = std::atan2(y, x) * TMath::RadToDeg();
  // de Broglie: lambda = h t / (m_n L); t in ns and L in mm give the factor 1e-6
  s.lambda = TMath::H() * tofNs / 1e+6 / kNeutronMass / (kSourceToSampleDistance + s.distance)
             * kMetreToAngstrom;
  s.dSpacing = s.lambda / 2. / std::sin(s.twotheta / 2. * TMath::DegToRad());
  return s;
}
}

void analysis_powtex()
{
  // Values of the current detection. The branches of powtex_ev (one entry per detected
  // neutron, described in CreatePowtexTree.C) are read straight into them, and the two
  // output trees write them under their own branch names.
  ULong64_t tofNs;
  Long64_t neutronIndex, voxelId;
  Int_t coat, stepNumber, detector, type, sector, cassette, plane, strip, wire;
  Double_t energy, smearedEnergy, weight, hitX, hitY, hitZ;
  Double_t voxelCentre[3];
  Scattering atHit, atVoxelCentre;

  TTree* inputTree =
      OpenTreeOrExit(kEventsRootFile, "powtex_ev", "UPDATE", "analysis/CreatePowtexTree.C");
  TFile* eventsFile = inputTree->GetCurrentFile();
  inputTree->SetBranchAddress("tof", &tofNs);
  inputTree->SetBranchAddress("step_no", &stepNumber);
  inputTree->SetBranchAddress("coat", &coat);
  inputTree->SetBranchAddress("id", &voxelId);
  inputTree->SetBranchAddress("detector", &detector);
  inputTree->SetBranchAddress("type", &type);
  inputTree->SetBranchAddress("sector", &sector);
  inputTree->SetBranchAddress("cassette", &cassette);
  inputTree->SetBranchAddress("plane", &plane);
  inputTree->SetBranchAddress("strip", &strip);
  inputTree->SetBranchAddress("wire", &wire);
  inputTree->SetBranchAddress("energy", &energy);
  inputTree->SetBranchAddress("weight", &weight);
  inputTree->SetBranchAddress("posx", &hitX);
  inputTree->SetBranchAddress("posy", &hitY);
  inputTree->SetBranchAddress("posz", &hitZ);
  inputTree->SetBranchAddress("neutron", &neutronIndex);

  eventsFile->cd();
  TTree* hitTree = new TTree("powtex_new", "powtex_new");
  hitTree->Branch("ntof", &tofNs, "ntof/l");               // time of flight, ns
  hitTree->Branch("nneutron", &neutronIndex, "nneutron/L");  // 1-based index in input file
  hitTree->Branch("ncoat", &coat, "ncoat/I");              // 10 cathode, 20 housing coating
  hitTree->Branch("nstep", &stepNumber, "nstep/I");        // number of the first step in the voxel
  hitTree->Branch("nid", &voxelId, "nid/L");               // voxel ID, docs/voxel_numbering.md
  hitTree->Branch("ndetector", &detector, "ndetector/I");  // 7 Mantel, 8/9 frontal/rear endcap
  hitTree->Branch("ntype", &type, "ntype/I");              // 0 Mantel, SUMO type 1..5
  hitTree->Branch("nsector", &sector, "nsector/I");        // position around the beam
  hitTree->Branch("ncassette", &cassette, "ncassette/I");  // Mantel segment, endcap cassette
  hitTree->Branch("nplane", &plane, "nplane/I");           // cathode side 0/1
  hitTree->Branch("nstrip", &strip, "nstrip/I");
  hitTree->Branch("nwire", &wire, "nwire/I");
  hitTree->Branch("nenergy", &smearedEnergy, "nenergy/D"); // deposited energy, smeared, MeV
  hitTree->Branch("nposx", &hitX, "nposx/D");              // hit position, mm
  hitTree->Branch("nposy", &hitY, "nposy/D");
  hitTree->Branch("nposz", &hitZ, "nposz/D");
  hitTree->Branch("nweight", &weight, "nweight/D");        // neutron weight from VITESS
  // Scattering quantities at the hit position; units in struct Scattering.
  hitTree->Branch("lambda", &atHit.lambda, "lambda/D");
  hitTree->Branch("twotheta", &atHit.twotheta, "twotheta/D");
  hitTree->Branch("phi", &atHit.phi, "phi/D");
  hitTree->Branch("rad", &atHit.distance, "rad/D");
  hitTree->Branch("d_spacing", &atHit.dSpacing, "d_spacing/F");

  TFile* calibrationFile = TFile::Open(kCalibrationRootFile.c_str(), "RECREATE");
  TTree* voxelTree = new TTree("powtex_new_cal", "powtex_new_cal");
  voxelTree->Branch("cweight", &weight, "cweight/D");
  voxelTree->Branch("nvoxel_x", &voxelCentre[0], "nvoxel_x/D");  // voxel centre, mm
  voxelTree->Branch("nvoxel_y", &voxelCentre[1], "nvoxel_y/D");
  voxelTree->Branch("nvoxel_z", &voxelCentre[2], "nvoxel_z/D");
  // Scattering quantities at the voxel centre; units in struct Scattering.
  voxelTree->Branch("twotheta_c", &atVoxelCentre.twotheta, "twotheta_c/D");
  voxelTree->Branch("phi_c", &atVoxelCentre.phi, "phi_c/D");
  voxelTree->Branch("rad_c", &atVoxelCentre.distance, "rad_c/D");
  voxelTree->Branch("lambda_c", &atVoxelCentre.lambda, "lambda_c/D");
  voxelTree->Branch("d_spacing_c", &atVoxelCentre.dSpacing, "d_spacing_c/F");

  // Lookup table of all voxel centres (Mantel and endcaps), indexed by the voxel ID.
  TTree* lookupTree = nullptr;
  if (!gSystem->AccessPathName(kLookupRootFile.c_str())) {
    TFile* lookupFile = TFile::Open(kLookupRootFile.c_str(), "READ");
    if (lookupFile && !lookupFile->IsZombie()) lookupTree = lookupFile->Get<TTree>("lookup_tree");
  }
  if (lookupTree) {
    lookupTree->SetBranchAddress("posx", &voxelCentre[0]);
    lookupTree->SetBranchAddress("posy", &voxelCentre[1]);
    lookupTree->SetBranchAddress("posz", &voxelCentre[2]);
    lookupTree->BuildIndex("id", true);  // 64-bit major index: the ID has 11 digits
  } else {
    std::cout << "No lookup table found: every voxel centre is NaN." << std::endl;
  }

  Long64_t nLookupMisses = 0;
  const Long64_t nDetections = inputTree->GetEntries();
  for (Long64_t i = 0; i < nDetections; i++) {
    inputTree->GetEntry(i);
    smearedEnergy = gRandom->Gaus(energy, energy * kEnergyResolutionFwhm / kFwhmOverSigma);
    atHit = ComputeScattering(hitX, hitY, hitZ, tofNs);

    // A detection without a lookup-table match is still written, with NaN coordinates,
    // so that both trees keep one entry per detection.
    const Long64_t lookupEntry = lookupTree ? lookupTree->GetEntryNumberWithIndex(voxelId) : -1;
    if (lookupEntry >= 0) {
      lookupTree->GetEntry(lookupEntry);
    } else {
      nLookupMisses++;
      voxelCentre[0] = voxelCentre[1] = voxelCentre[2] = TMath::QuietNaN();
    }
    atVoxelCentre = ComputeScattering(voxelCentre[0], voxelCentre[1], voxelCentre[2], tofNs);

    hitTree->Fill();
    voxelTree->Fill();
  }

  eventsFile->cd();
  hitTree->Write(nullptr, TObject::kOverwrite);
  calibrationFile->cd();
  voxelTree->Write(nullptr, TObject::kOverwrite);

  std::cout << "powtex_new and powtex_new_cal: " << hitTree->GetEntries() << " detections"
            << std::endl;
  if (nLookupMisses > 0) {
    std::cout << "WARNING: " << nLookupMisses << " event(s) had no lookup-table match; their "
              << "voxel coordinates are NaN." << std::endl;
  }
  calibrationFile->Close();
  eventsFile->Close();
}
