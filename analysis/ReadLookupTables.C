//******************************************************************************
// ReadLookupTables.C
//
// Reads the Mantle and the endcap lookup tables written by Powtex
// (WriteLookupTable in src/LookupTableWriter.cc) into one tree, lookup_tree in
// data/output/powtex_lookup.root. Both files have the same columns:
//   id detector type sector cassette plane strip wire x y z
// (x y z = voxel centre in mm). A file is absent when its detector is disabled;
// it is then skipped. ComputeScattering.C finds a voxel by its id
// (docs/voxel_numbering.md).
// Usage, from the project root: root -l -q 'analysis/ReadLookupTables.C()'
//******************************************************************************
#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>

#include "../include/PowtexShared.hh"
#include "AnalysisHelpers.h"

void ReadLookupTables()
{
  gSystem->mkdir(kOutputDir.c_str(), true);
  TFile outputFile(kLookupRootFile.c_str(), "RECREATE");
  TTree* tree = new TTree("lookup_tree", "lookup_tree");

  // The first ReadFile call creates the branches; later calls append to them.
  const char* columns = "id/L:detector/I:type/I:sector/I:cassette/I:plane/I:strip/I:wire/I:"
                        "posx/D:posy/D:posz/D";
  for (const std::string& name : {PowtexDetectorIds::kMantleLookupTableFile,
                                  PowtexDetectorIds::kSumoLookupTableFile}) {
    if (gSystem->AccessPathName(name.c_str())) {
      std::cout << "Couldn't open file " << name << " (detector disabled?), skipped" << std::endl;
      continue;
    }
    const Long64_t nLines = tree->ReadFile(name.c_str(), tree->GetNbranches() ? "" : columns);
    std::cout << nLines << " voxels read from " << name << std::endl;
  }

  tree->Write();
  std::cout << "lookup_tree: " << tree->GetEntries() << " voxels" << std::endl;
}
