//******************************************************************************
// CreatePowtexTree.C
//
// Reads Powtex's detections (data/intermediate_files/myfile_info.txt, one line
// per detected neutron) into the tree powtex_ev in data/output/powtex.root.
// Usage, from the project root: root -l -q 'analysis/CreatePowtexTree.C()'
//******************************************************************************
#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>

#include "../include/PowtexShared.hh"
#include "AnalysisHelpers.h"

void CreatePowtexTree()
{
  const std::string& inputFile = PowtexDetectorIds::kHitsFile;
  if (gSystem->AccessPathName(inputFile.c_str())) {
    std::cerr << "ERROR: " << inputFile << " not found." << std::endl;
    std::cerr << "Run Geant4 POWTEX simulation first." << std::endl;
    gSystem->Exit(1);
  }

  gSystem->mkdir(kOutputDir.c_str(), true);
  TFile outputFile(kEventsRootFile.c_str(), "RECREATE");
  TTree* tree = new TTree("powtex_ev", "powtex_ev");

  // One branch per column of myfile_info.txt, in file order:
  //   tof      time of flight at the end of the reaction product's first step in the
  //            detection voxel, ns
  //   step_no  number of that step in the reaction product's track
  //   coat     origin of the reaction product: 10 cathode coating, 20 housing coating
  //   id ... wire  voxel ID and its fields (docs/voxel_numbering.md):
  //            detector 7 Mantel, 8 frontal endcap, 9 rear endcap; type 0 Mantel,
  //            SUMO type 1..5 on the endcaps; sector, cassette, plane (cathode side 0/1),
  //            strip, wire, all 0-based
  //   weight   neutron weight from VITESS
  //   energy   energy deposited by the alpha and 7Li in the detection voxel, MeV
  //   posx, posy, posz  end point of the reaction product's first step in the voxel, mm
  //   neutron  1-based count of the neutron among the data lines of the input file
  // A line that does not match is skipped with a warning by ReadFile.
  const Long64_t nLines = tree->ReadFile(
      inputFile.c_str(),
      "tof/l:step_no/I:coat/I:id/L:detector/I:type/I:sector/I:cassette/I:plane/I:strip/I:"
      "wire/I:weight/D:energy/D:posx/D:posy/D:posz/D:neutron/L",
      '\t');

  tree->Write();
  std::cout << "powtex_ev: " << nLines << " detections read from " << inputFile << std::endl;
}
