#include "TFile.h"
#include "TTree.h"
#include <cstdio>
#include <iostream>
#include <string>
#include "../include/PowtexShared.hh"

// Usage: root -l -q 'analysis/ReadLookupTables.C()'
// Run this from the project root directory.
// Reads the Mantel and the endcap lookup tables written by Powtex
// (MantelLookupTableWriter / SumoLookupTableWriter) into one tree, lookup_tree in
// powtex_lookup.root. Both files have the same columns:
//   id detector type sector cassette plane strip wire x y z
// A file is absent when its detector is disabled; it is then skipped.
// analysis_powtex.C finds a voxel by its id (docs/voxel_numbering.md).

void ReadLookupTables()
{
     TFile rf("powtex_lookup.root","RECREATE");
     TTree* t=new TTree("lookup_tree","lookup_tree");

     Long64_t id;
     int detector,type,sector,cassette,plane,strip,wire;
     double posx,posy,posz;

     t->Branch("id",&id,"id/L");
     t->Branch("detector",&detector,"detector/I");
     t->Branch("type",&type,"type/I");
     t->Branch("sector",&sector,"sector/I");
     t->Branch("cassette",&cassette,"cassette/I");
     t->Branch("plane",&plane,"plane/I");
     t->Branch("strip",&strip,"strip/I");
     t->Branch("wire",&wire,"wire/I");
     t->Branch("posx",&posx,"posx/D");
     t->Branch("posy",&posy,"posy/D");
     t->Branch("posz",&posz,"posz/D");

     for (const std::string& name : {PowtexDetectorIds::kMantelLookupTableFile,
                                     PowtexDetectorIds::kSumoLookupTableFile}) {
          FILE* fp=fopen(name.c_str(),"r");
          if (fp==nullptr) {
               printf("Couldn't open file %s (detector disabled?), skipped\n",name.c_str());
               continue;
          }
          printf("Reading the lookup table %s\n",name.c_str());
          while (fscanf(fp,"%lld %d %d %d %d %d %d %d %lf %lf %lf",
                        &id,&detector,&type,&sector,&cassette,&plane,&strip,&wire,
                        &posx,&posy,&posz)==11)
               t->Fill();
          fclose(fp);
     }

     t->Write();
     std::cout<<"the lookup tree has "<<t->GetEntries()<<" entries."<<std::endl;
}
