//******************************************************************************
// ExportDetections.C
//
// Writes every detection of powtex_new (data/output/powtex.root) with the voxel
// centre from its friend tree powtex_new_cal to data/output/detections.csv
// (tab-separated, one line per detection). Columns of the voxel ID:
// docs/voxel_numbering.md.
// Usage, from the project root: root -l -q 'analysis/ExportDetections.C()'
//******************************************************************************
#include "TTree.h"

#include <fstream>
#include <iostream>

#include "../include/PowtexShared.hh"
#include "AnalysisHelpers.h"

void ExportDetections()
{
  using namespace PowtexDetectorIds;

  TTree* tree =
      OpenTreeOrExit(kEventsRootFile, "powtex_new", "READ", "analysis/ComputeScattering.C");
  tree->AddFriend(OpenTreeOrExit(kCalibrationRootFile, "powtex_new_cal", "READ",
                                 "analysis/ComputeScattering.C"));

  Int_t detector, type, sector, cassette, plane, strip, wire;
  Double_t hitX, hitY, hitZ, voxelX, voxelY, voxelZ, lambda, weight;
  ULong64_t tofNs;
  Long64_t voxelId;
  tree->SetBranchAddress("nid", &voxelId);
  tree->SetBranchAddress("ndetector", &detector);
  tree->SetBranchAddress("ntype", &type);
  tree->SetBranchAddress("nsector", &sector);
  tree->SetBranchAddress("ncassette", &cassette);
  tree->SetBranchAddress("nplane", &plane);
  tree->SetBranchAddress("nstrip", &strip);
  tree->SetBranchAddress("nwire", &wire);
  tree->SetBranchAddress("ntof", &tofNs);
  tree->SetBranchAddress("lambda", &lambda);
  tree->SetBranchAddress("nweight", &weight);
  tree->SetBranchAddress("nposx", &hitX);
  tree->SetBranchAddress("nposy", &hitY);
  tree->SetBranchAddress("nposz", &hitZ);
  tree->SetBranchAddress("nvoxel_x", &voxelX);
  tree->SetBranchAddress("nvoxel_y", &voxelY);
  tree->SetBranchAddress("nvoxel_z", &voxelZ);

  std::ofstream csv(kDetectionsCsvFile);
  csv << "detector\tvoxel_id\ttof [ns]\tlambda [A]\tweight\ttype\tsector\tcassette\tplane\tstrip\t"
         "wire\tx_pos [mm]\ty_pos [mm]\tz_pos [mm]\tvoxel_x [mm]\tvoxel_y [mm]\tvoxel_z [mm]\n";
  const Long64_t nEntries = tree->GetEntries();
  for (Long64_t i = 0; i < nEntries; i++) {
    tree->GetEntry(i);
    csv << DetectorName(detector) << "\t" << voxelId << "\t" << tofNs << "\t" << lambda << "\t"
        << weight << "\t" << type << "\t" << sector << "\t" << cassette << "\t" << plane << "\t"
        << strip << "\t" << wire << "\t" << hitX << "\t" << hitY << "\t" << hitZ << "\t"
        << voxelX << "\t" << voxelY << "\t" << voxelZ << "\n";
  }
  std::cout << nEntries << " detections written to " << kDetectionsCsvFile << std::endl;
}
