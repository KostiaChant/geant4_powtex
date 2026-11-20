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
#include "../include/analysis_paths.h"

using namespace std;

//Usage: .L analysis/CreatePowtexTree.C / CreatePowtexTree()
// Run this from the project root directory 

void CreatePowtexTree()
{
     TTree* t=new TTree("powtex_ev","powtex_ev");
     
     Double_t posx,posy,posz,energy,weight;
     Int_t ss_no,module,voxel,scopy,seg,coat,step_no,sec_no;
     ULong64_t tof;
     Long64_t neutron;

     // see below the description of the variables 
     
     t->Branch("tof",&tof,"tof/l");
     t->Branch("step_no",&step_no,"step_no/I");
     t->Branch("coat",&coat,"coat/I");
     t->Branch("ss_no",&ss_no,"ss_no/I");
     t->Branch("sec_no",&sec_no,"sec_no/I");
     t->Branch("module",&module,"module/I");
     t->Branch("seg",&seg,"seg/I");
     t->Branch("voxel",&voxel,"voxel/I");
     t->Branch("scopy",&scopy,"scopy/I");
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

     fin.open(kHitsFile);  
     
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
        // if (row.size() < 14) continue;   // blank or truncated line

	    tof=stol(row[0]);
        step_no=stod(row[1]);           // step number of the track
        coat=stod(row[2]);           // event origin =10 if cathode, =20 if housing 
        ss_no=stod(row[3]);           //  sumo number 
        sec_no=stod(row[4]);         // sector number, needed for HR and SANS
        module=stod(row[5]);           //  Mantel module number; SUMO type 1..5 on the endcaps
        seg=stod(row[6]);     // position of the segment in the module: =4 ==> upper half, =3 ==>lower half
        voxel=stod(row[7]);            // strip*100 + wire
        scopy=stod(row[8]);          // cathode side 0/1
        weight=stod(row[9]);       // weight detected neutron, from McStas
	    energy=stod(row[10]);       // energy reaction product
        posx=stod(row[11]);
        posy=stod(row[12]);
        posz=stod(row[13]);
        neutron=stoll(row.at(14));     // the neutron's number in the input file (1-based)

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
	
	
