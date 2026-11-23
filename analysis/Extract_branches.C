#include <iostream>
#include "TFile.h"
#include "TTree.h"
#include <fstream>
#include "../include/PowtexShared.hh"

using namespace std;

void DumpTreeToTXT(){

  gSystem->Exec("rm -f detections.csv");

  TFile *f=new TFile("data/output/powtex.root"); // opens the root file from pipeline output
  TTree *tr=(TTree*)f->Get("powtex_new"); // creates the TTree object
  tr->AddFriend("powtex_new_cal","data/output/powtex_new_cal.root");
//  tr->Scan("ntof"); // prints the content on the screen

  int ndetector,ntype,nsector,ncassette,nplane,nstrip,nwire; // create variables of the same type as the branches you want to access
  double nposx,nposy,nposz,nvoxel_x,nvoxel_y,nvoxel_z,lambda;
  ULong64_t ntof;
  Long64_t nid;

  tr->SetBranchAddress("nid",&nid);
  tr->SetBranchAddress("ndetector",&ndetector);
  tr->SetBranchAddress("ntype",&ntype);
  tr->SetBranchAddress("nsector",&nsector);
  tr->SetBranchAddress("ncassette",&ncassette);
  tr->SetBranchAddress("nplane",&nplane);
  tr->SetBranchAddress("nstrip",&nstrip);
  tr->SetBranchAddress("nwire",&nwire);
  tr->SetBranchAddress("ntof",&ntof);
  tr->SetBranchAddress("lambda",&lambda);
  tr->SetBranchAddress("nposx",&nposx); 
  tr->SetBranchAddress("nposy",&nposy); 
  tr->SetBranchAddress("nposz",&nposz); 
  tr->SetBranchAddress("nvoxel_x",&nvoxel_x); 
  tr->SetBranchAddress("nvoxel_y",&nvoxel_y); 
  tr->SetBranchAddress("nvoxel_z",&nvoxel_z); 

  ofstream myfile;
  myfile.open ("detections.csv");
  // id and its fields: docs/voxel_numbering.md
  myfile<<"detector"<<"\t"<<"voxel_id"<<"\t"<<"tof [ns]"<<"\t"<<"lambda [A]"<<"\t"<<"type"<<"\t"<<"sector"<<"\t"<<"cassette"<<"\t"<<"plane"<<"\t"<<"strip"<<"\t"<<"wire"<<"\t"<<"x_pos [mm]"<<"\t"<<"y_pos [mm]"<<"\t"<<"z_pos [mm]"<<"\t"<<"voxel_x [mm]"<<"\t"<<"voxel_y [mm]"<<"\t"<<"voxel_z [mm]\n";

  for (int i=0;i<tr->GetEntries();i++){
    // loop over the tree
    tr->GetEntry(i);

//    if (sumo==7 && module<=10 && wire==16 && strip==1)

  	myfile<<PowtexDetectorIds::DetectorName(ndetector)<<"\t"<<nid<<"\t"<<ntof<<"\t"<<lambda<<"\t"<<ntype<<"\t"<<nsector<<"\t"<<ncassette<<"\t"<<nplane<<"\t"<<nstrip<<"\t"<<nwire<<"\t"<<nposx<<"\t"<<nposy<<"\t"<<nposz<<"\t"<<nvoxel_x<<"\t"<<nvoxel_y<<"\t"<<nvoxel_z<<"\n";

  }
  

  myfile.close();
}

// Entry point matching filename for ROOT macro execution
void Extract_branches()
{
  DumpTreeToTXT();
}