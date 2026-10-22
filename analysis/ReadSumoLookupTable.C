#include "TF1.h"
#include "TH1.h"
#include "TH3.h"
#include "TMath.h"
#include "TSystem.h"
#include "TRandom.h"
#include "stdio.h"
#include "stdlib.h"
#include "iostream"

// Usage: .L analysis/ReadSumoLookupTable.C / ReadSumoLookupTable()
// Run this from the project root directory
// Parses SumoLookupTablePowtex.txt (endcap voxel lookup table, written by
// EndcapDetectorBuilder.cc / SumoLookupTableWriter.cc) into its own tree,
// analogous to ReadLookupTable.C for the Mantel. Kept separate because the
// two lookup files have different column layouts and index conventions.

void ReadSumoLookupTable()
{
     TTree* t=new TTree("sumo_lookup_tree","sumo_lookup_tree");

     double posx,posy,posz;
     int detID,sector,module,cassette,wire,strip,counter;
     UInt_t indexiE,indexjE;

     t->Branch("detID",&detID,"detID/I");
     t->Branch("sector",&sector,"sector/I");
     t->Branch("module",&module,"module/I");
     t->Branch("cassette",&cassette,"cassette/I");
     t->Branch("wire",&wire,"wire/I");
     t->Branch("strip",&strip,"strip/I");
     t->Branch("counter",&counter,"counter/I");   // cathode side 0/1
     t->Branch("indexiE",&indexiE,"indexiE/i");
     t->Branch("indexjE",&indexjE,"indexjE/i");
     t->Branch("posx",&posx,"posx/D");
     t->Branch("posy",&posy,"posy/D");
     t->Branch("posz",&posz,"posz/D");

 cout<<"   "<<endl;

 gSystem->Exec("rm -f powtex_sumo_lookup.root");

 cout<<"removing the old root file....done!"<<endl;

 TFile *rf=new TFile("powtex_sumo_lookup.root","new");

char hname[64];
     sprintf(hname,"data/intermediate_files/SumoLookupTablePowtex.txt");

     cout<<"    "<<endl;

     printf("Reading the data file %s\n",hname);

     FILE* fp=fopen(hname,"r");

     char line[128];

     if(fp!=NULL)
      {
      while(fgets(line,128,fp) != NULL)
       {
        sscanf(line,"%d %d %d %d %d %d %d %lf %lf %lf",
               &detID,&sector,&module,&cassette,&wire,&strip,&counter,
               &posx,&posy,&posz);

        // Same index convention used on the event side in analysis_powtex.C:
        // detID/sector/module/side pick the (module,segment) group; cassette/
        // strip/wire pick the voxel within it.
        indexiE = detID*100000 + sector*1000 + module*10 + counter;
        indexjE = cassette*10000 + strip*100 + wire;

        t->Fill();
       }

        fclose(fp);
      }
     else printf("Couldn't open file %s! (endcap detectors disabled?)\n",hname);

	t->Write();

     cout<<"  "<<endl;

     cout<<"Filling the SUMO lookup tree...done!"<<endl;
     cout<<"the tree has "<<t->GetEntries()<<" entries."<<endl;

     rf->Close();

}
