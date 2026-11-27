#include "TF1.h"
#include "TH1.h"
#include "TH3.h"
#include "TMath.h"
#include "TSystem.h"
#include "TRandom.h"
#include "TGraph.h"
#include "stdio.h"
#include "stdlib.h"
#include <iostream>
#include <vector>
#include <sstream>
#include <fstream>
#include <iostream>
#include <string>
#include <cstring>
#include <limits>
#include "../include/PowtexShared.hh"

using namespace std;

//Usage: .L analysis/CreatePowtexTree.C / CreatePowtexTree()
// Run this from the project root directory 

void CreatePowtexTree()
{
     TTree* t=new TTree("powtex_ev","powtex_ev");
     
     Double_t posx,posy,posz,energy,weight;
     Int_t detector,type,sector,cassette,plane,strip,wire,coat,step_no;
     ULong64_t tof;
     Long64_t id,neutron;

     // see below the description of the variables 
     
     t->Branch("tof",&tof,"tof/l");
     t->Branch("step_no",&step_no,"step_no/I");
     t->Branch("coat",&coat,"coat/I");
     t->Branch("id",&id,"id/L");
     t->Branch("detector",&detector,"detector/I");
     t->Branch("type",&type,"type/I");
     t->Branch("sector",&sector,"sector/I");
     t->Branch("cassette",&cassette,"cassette/I");
     t->Branch("plane",&plane,"plane/I");
     t->Branch("strip",&strip,"strip/I");
     t->Branch("wire",&wire,"wire/I");
     t->Branch("energy",&energy,"energy/D");
     t->Branch("weight",&weight,"weight/D");
     t->Branch("posx",&posx,"posx/D");
     t->Branch("posy",&posy,"posy/D");
     t->Branch("posz",&posz,"posz/D");
     t->Branch("neutron",&neutron,"neutron/L");
     
 gSystem->Exec("rm powtex.root");
 // #TODO: could this be replaced by "TFile rf("powtex.root", "RECREATE");" instead?
 TFile *rf=new TFile("powtex.root","new");

	vector<string> row;
	string line,word;

	fstream fin;

     fin.open(PowtexDetectorIds::kHitsFile);  
     
     cout<<"    "<<endl;
     
     cout<<"Reading the data file..."<<endl;
     
      // read an entire row and store it in a string variable 'line';
      // getline() returns the stream which has conversion to bool
      // for if-like usage indicating whether the read was successful
      while (getline(fin, line))
       {
        
        row.clear();
        
       // used for breaking words
        
        stringstream s(line);
        
        // read every column data of a row and store it in a string variable, 'word'
        
        while (getline(s, word, '\t')){
        
        // add all the column data of a row to a vector
       
        	row.push_back(word);
        
		//      cout<<"word ="<<word<<endl;    
        
        	}

        // #TODO decide what to do with the blank or truncated lines
        // if (row.size() < 17) continue;   // blank or truncated line

	    tof=stol(row[0]);
        step_no=stod(row[1]);           // step number of the track
        coat=stod(row[2]);           // event origin =10 if cathode, =20 if housing 
        // voxel ID and its fields, see docs/voxel_numbering.md
        id=stoll(row[3]);
        detector=stoi(row[4]);       // 7 Mantel, 8 frontal endcap, 9 rear endcap
        type=stoi(row[5]);           // 0 Mantel, SUMO type 1..5 on the endcaps
        sector=stoi(row[6]);         // position around the beam, 0-based
        cassette=stoi(row[7]);       // Mantel segment or endcap cassette, 0-based
        plane=stoi(row[8]);          // cathode side 0/1
        strip=stoi(row[9]);
        wire=stoi(row[10]);
        weight=stod(row[11]);       // weight detected neutron, from McStas
	    energy=stod(row[12]);       // energy reaction product
        posx=stod(row[13]);
        posy=stod(row[14]);
        posz=stod(row[15]);
        neutron=stoll(row.at(16));     // 1-based count of the neutron among the data lines of the input file

	  //	  cout<<"tof ="<<tof<<"posx ="<<posx<<endl;
		t->Fill();

	
	}
	
        fin.close();
	t->Write();
	
	cout<<"Fill data tree...done"<<endl; 
	cout<<"The data tree has "<<t->GetEntries()<<" entries."<<endl; 
	cout<<"  "<<endl;
	
		 

}

// Backward-compatible alias for older documentation/scripts.
void CreatePowtexRootFile()
{
        CreatePowtexTree();
}
	
	
