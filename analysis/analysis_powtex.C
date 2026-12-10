#include "TF1.h"
#include "TH1.h"
#include "TH3.h"
#include "TMath.h"
#include "TSystem.h"
#include "TRandom.h"
#include "stdio.h"
#include "stdlib.h"
#include "../include/const_for_POWTEX.h"
#include <iostream>

//Usage: .L analysis/analysis_powtex.C / analysis()
// to be used with the powtex.root file created by using CreatePowtexTree.C
// Run this from the project root directory


void analysis()
{


TFile* file = TFile::Open("powtex.root","update");

TTree* tree = (TTree*)file->Get("powtex_ev"); 

const int nevents = tree->GetEntries();

double* vposx=new double[nevents]();
double* vposy=new double[nevents]();
double* vposz=new double[nevents]();
unsigned long int* vtof=new unsigned long int[nevents]();
double* venergy=new double[nevents]();
double* vweight=new double[nevents]();
int* vsn=new int[nevents]();
Long64_t* vid=new Long64_t[nevents]();
int* vdetector=new int[nevents]();
int* vtype=new int[nevents]();
int* vsector=new int[nevents]();
int* vcassette=new int[nevents]();
int* vplane=new int[nevents]();
int* vstrip=new int[nevents]();
int* vwire=new int[nevents]();
int* vmult=new int[nevents]();
int* vcoat=new int[nevents]();
Long64_t* vneutron=new Long64_t[nevents]();

Double_t energy,posx,posy,posz,weight;
Int_t coat,step_no,detector,type,sector,cassette,plane,strip,wire;
ULong64_t tof;
Long64_t id,neutron;

//Branches from the powtex.root tree created at the previous step by running CreatePowtexTree.C

tree->SetBranchAddress("tof",&tof);   // time of flight
tree->SetBranchAddress("coat",&coat);  // identifier for the Boron layer
tree->SetBranchAddress("step_no",&step_no);    // some GEANT4 variable
// voxel ID and its fields, see docs/voxel_numbering.md
tree->SetBranchAddress("id",&id);
tree->SetBranchAddress("detector",&detector);  // 7 Mantel, 8 frontal endcap, 9 rear endcap
tree->SetBranchAddress("type",&type);          // 0 Mantel, SUMO type 1..5
tree->SetBranchAddress("sector",&sector);      // position around the beam
tree->SetBranchAddress("cassette",&cassette);  // Mantel segment or endcap cassette
tree->SetBranchAddress("plane",&plane);        // cathode side 0/1
tree->SetBranchAddress("strip",&strip);
tree->SetBranchAddress("wire",&wire);

tree->SetBranchAddress("energy",&energy);  // energy deposited in gas by the reaction product
tree->SetBranchAddress("posx",&posx);   // x-pos of the detected neutron
tree->SetBranchAddress("posy",&posy);   // y-pos of the detected neutron
tree->SetBranchAddress("posz",&posz);   // z-pos of the detected neutron
tree->SetBranchAddress("weight",&weight);   // weight neutron
tree->SetBranchAddress("neutron",&neutron);   // 1-based index of the neutron in the input file

if ((TTree*) file->Get("powtex_new"))
	{cout<<"Found an old tree, I am going to delete it!"<<endl; 
	 gDirectory->Delete("powtex_new");
	 cout<<"....Done!"<<endl; cout<<" "<<endl; }
	
cout<<"now I am going to create the new tree!"<<endl; 
TTree* newt=new TTree("powtex_new","powtex_new");
cout<<"....Done!"<<endl; 
cout<<" "<<endl; 
     
double nposx,nposy,nposz,nenergy;
int ndetector,ntype,nsector,ncassette,nplane,nstrip,nwire;
ULong64_t ntof;
Long64_t nid,nneutron;
int ncoat,nstep;
double rad,twotheta,phi,lambda,nweight;
float d_spacing;

//Branches in the new data tree
     
newt->Branch("ntof",&ntof,"ntof/l");  // tof is in ms
newt->Branch("nneutron",&nneutron,"nneutron/L");  // 1-based index of the neutron in the input file
newt->Branch("ncoat",&ncoat,"ncoat/I");  // event origin housing coating or cathode coating
newt->Branch("nstep",&nstep,"nstep/I");  // the step number of the neutron detection in B4C
newt->Branch("nid",&nid,"nid/L");    // voxel ID, docs/voxel_numbering.md
newt->Branch("ndetector",&ndetector,"ndetector/I");  // 7 Mantel, 8 frontal endcap, 9 rear endcap
newt->Branch("ntype",&ntype,"ntype/I");    // 0 Mantel, SUMO type 1..5
newt->Branch("nsector",&nsector,"nsector/I");    // position around the beam
newt->Branch("ncassette",&ncassette,"ncassette/I");  // Mantel segment or endcap cassette
newt->Branch("nplane",&nplane,"nplane/I");  // cathode side 0/1
newt->Branch("nstrip",&nstrip,"nstrip/I");      // strip number
newt->Branch("nwire",&nwire,"nwire/I");      // wire number
newt->Branch("nenergy",&nenergy,"nenergy/D");  //energy deposited in gas by the reaction product 
newt->Branch("nposx",&nposx,"nposx/D");      // x pos of the detected neutron
newt->Branch("nposy",&nposy,"nposy/D");     // y pos of the detected neutron
newt->Branch("nposz",&nposz,"nposz/D");       // z pos of the detected neutron
newt->Branch("nweight",&nweight,"nweight/D");    //weight neutron (probability)
newt->Branch("lambda",&lambda,"lambda/D");     //calculated wavelength 
newt->Branch("twotheta",&twotheta,"twotheta/D");  //calculated scattering angle theta
newt->Branch("phi",&phi,"phi/D");            // calculated scattering angle phi
  
newt->Branch("rad",&rad,"rad/D");      // distance interaction voxel from the sample
newt->Branch("d_spacing",&d_spacing,"d_spacing/F");    // calculated d_spacing

// mapping root file, containing the mapping tree 

TFile* ffile = TFile::Open("powtex_new_cal.root","recreate");

if ((TTree*) ffile->Get("powtex_new_cal"))
	{cout<<"Found an old cal tree, I am going to delete it!"<<endl; 
	 gDirectory->Delete("powtex_new_cal");
	 cout<<"....Done!"<<endl; cout<<" "<<endl; }
	
cout<<"now I am going to create the new calibration tree!"<<endl; 
TTree* fnewt=new TTree("powtex_new_cal","powtex_new_cal");
cout<<"....Done!"<<endl; 
cout<<" "<<endl; 

double rad_c,lambda_c,twotheta_c,phi_c,cweight;
ULong64_t ntof_c,ntof_t;
double nvoxel_x,nvoxel_y,nvoxel_z,nangle;
int mm;
float d_spacing_c;

fnewt->Branch("cweight",&cweight,"cweight/D");    // weight neutron
fnewt->Branch("nvoxel_x",&nvoxel_x,"nvoxel_x/D");  // x position of voxel centre (=wire position in the real detector)
fnewt->Branch("nvoxel_y",&nvoxel_y,"nvoxel_y/D");   // y position of voxel centre (=wire position in the real detector)
fnewt->Branch("nvoxel_z",&nvoxel_z,"nvoxel_z/D");   // z position of voxel centre (=wire position in the real detector)
fnewt->Branch("twotheta_c",&twotheta_c,"twotheta_c/D");  // theta angle of the voxel center
fnewt->Branch("nangle",&nangle,"nangle/D");   // inclination angle of the Boron layer at the interaction point
fnewt->Branch("phi_c",&phi_c,"phi_c/D");    // phi angle of the voxel center
fnewt->Branch("rad_c",&rad_c,"rad_c/D");
fnewt->Branch("ntof_c",&ntof_c,"ntof_c/l");   //tof calculated wrt the voxel centre
fnewt->Branch("lambda_c",&lambda_c,"lambda_c/D");  //lambda calculated wrt the voxel centre
fnewt->Branch("d_spacing_c",&d_spacing_c,"d_spacing_c/F");  //d_spacing calculated wrt the voxel centre


// loop through the original events in the powtex.root tree

for (Long64_t i=0; i<nevents; i++){

  	tree->GetEntry(i);
		
	    vtof[i] = tof;
        vcoat[i] = coat;     // event origin, housing or cathode coatings
        vsn[i] = step_no;
        vid[i] = id;
        vdetector[i] = detector;
        vtype[i] = type;
        vsector[i] = sector;
        vcassette[i] = cassette;
        vplane[i] = plane;
        vstrip[i] = strip;
        vwire[i] = wire;
	
        venergy[i] = energy;
        vweight[i] = weight;
        vposx[i] = posx;
        vposy[i] = posy;
        vposz[i] = posz;
        vneutron[i] = neutron;
}

// Each line of myfile_info.txt is one detected neutron (the simulation writes only the
// voxel with the largest energy deposit), so no merging of lines is needed.

file->cd();

// save the data in the new tree called powtex_new
	
  for (Long64_t i=0; i<nevents; i++){
  
  	if (venergy[i] != 0){
	
        ntof = vtof[i];   // tof neutron in ms
		nneutron = vneutron[i];
		ncoat = vcoat[i];  // event origin, =10 is cathode, =20 if housing
		nstep = vsn[i];            // step number of the detection in B4C
		nid = vid[i];
		ndetector = vdetector[i];
		ntype = vtype[i];
		nsector = vsector[i];
		ncassette = vcassette[i];
		nplane = vplane[i];
		nstrip = vstrip[i];
		nwire = vwire[i];
		nweight = vweight[i];
		nposx = vposx[i];
		nposy = vposy[i];
		nposz = vposz[i];
        		
		Double_t std_fwhm = venergy[i]*0.10/2.35;
        Double_t rnd = gRandom->Gaus(venergy[i],std_fwhm);
		nenergy = rnd;  // energy deposited in gas, randomized
//		nenergy = venergy[i];  // energy deposited in gas, not randomized
		
	    rad = sqrt(nposx*nposx+nposy*nposy+nposz*nposz);  // distance voxel from the sample in mm
		
        twotheta = 180 - acos(-nposz/rad)*180./pi; // 2theta angle
    	phi = 2*atan(nposx/rad)*180/pi; //  phi angle
	    lambda = hp*ntof/1e+6/mn/(L0+rad)*m2a;  // Vitess file
	    
	    d_spacing = lambda/2/sin(twotheta/2*pi/180.);
		
		newt->Fill();
		
	}
	
		
//	cout<<"ncopy, factor, wire, segment "<<ncopy<<", "<<factor<<", "<<wire<<", "<<segment<<endl;  
	

}

	cout<<"   "<<endl; 
	newt->Write(0,TObject::kOverwrite); //because I don't want to create a new key for the new tree every time I execute the code
	cout<<"Writing the new tree...done"<<endl; 
	
	cout<<"number of entries in the old tree is "<<nevents<<endl; 
	cout<<" "<<endl; 
	
	delete[] vposx;delete[] vposy;delete[] vposz;delete[] vtof;delete[] venergy;delete[] vsn;
	delete[] vid; delete[] vdetector; delete[] vtype; delete[] vsector; delete[] vcassette;
	delete[] vplane; delete[] vwire; delete[] vstrip; delete[] vweight;delete[] vcoat;delete[] vneutron;
	
		 

// Lookup table of all voxel centres (Mantel and endcaps), written by ReadLookupTables.C
// and indexed by the voxel ID.
TFile* lfile = TFile::Open("powtex_lookup.root","read");
TTree* ltree = nullptr;
TLeaf *mx=nullptr,*my=nullptr,*mz=nullptr;
if (lfile && !lfile->IsZombie()) {
	ltree = (TTree*)lfile->Get("lookup_tree");
	if (ltree) {
		mx = ltree->GetBranch("posx")->GetLeaf("posx");
		my = ltree->GetBranch("posy")->GetLeaf("posy");
		mz = ltree->GetBranch("posz")->GetLeaf("posz");
		//TRandom myrnd(12345); myrnd.Rndm()*0.1 + variable to be randomized
		ltree->BuildIndex("id",true);   // 64-bit major index: the ID has 11 digits
	}
}
if (!ltree) cout<<"No lookup table found -- skipping the calibration."<<endl;

int noev = newt->GetEntries();
int nmiss = 0;

for (Long64_t k=0; k<noev; k++){

        newt->GetEntry(k);

	    cweight = nweight;

	    // A detection without a lookup-table match still fills the tree, with NaN
	    // coordinates, so powtex_new_cal stays entry-aligned with powtex_new (the CSV
	    // export pairs them as friend trees by entry number).
	    Long64_t ev = ltree ? ltree->GetEntryNumberWithIndex(nid) : -1;
	    if (ev >= 0) {
	    	ltree->GetEntry(ev);
	    	nvoxel_x = mx->GetValue(0);
	    	nvoxel_y = my->GetValue(0);
	    	nvoxel_z = mz->GetValue(0);
	    } else {   // no match, or no lookup table
	    	nmiss++;
	    	nvoxel_x = nvoxel_y = nvoxel_z = TMath::QuietNaN();
	    }

//	        cout<<"event number in lookup rootfile = "<<ev<<endl;
//	        cout<<"event number in powtex rootfile = "<<k<<endl;

	     ffile->cd();

	     rad_c = sqrt(nvoxel_x*nvoxel_x+nvoxel_y*nvoxel_y+nvoxel_z*nvoxel_z);  // in mm

         twotheta_c = 180 - acos(-nvoxel_z/rad_c)*180./pi; // this one works for EndCap
    	 phi_c = 2*atan(nvoxel_x/rad_c)*180/pi; // EndCap
	     lambda_c = hp*ntof/1e+6/mn/(L0+rad_c)*m2a; // use this for the Vitess data file

	     d_spacing_c = lambda_c/2/sin(twotheta_c/2*pi/180.);

	     fnewt->Fill();

}

	ffile->cd();
	fnewt->Write(0,TObject::kOverwrite); //because I don't want to create a new key for the new tree every time I execute the code
	cout<<"Writing the new cal tree...done"<<endl;

	cout<<"number of entries in the new tree is "<<noev<<endl;
	if (nmiss>0) cout<<"WARNING: "<<nmiss<<" event(s) had no lookup-table match; their voxel coordinates are NaN."<<endl;
	cout<<" "<<endl;
	
//  ROOT commands for plots and drawings

// If you want to fit a peak with FitPeaks.C do not use the "hist" option for the spectrum!!!
//otherwise it won't draw the fit function 
// 
//TGeoManager *geom = TGeoManager::Import("hmbGeo.gdml")
//geom->GetTopVolume()->Draw("ogl")
//

//		powtex_new->AddFriend("powtex_new_cal","powtex_new_cal.root")
//      reminder in the ROOT prompt fmod(voxel-4,32) = (voxel - 4) % 32
//      powtex_new->Draw("d_spacing_c>>dspc(3500,0,7)","cweight*(twotheta_c>85 && twotheta_c<95)","ehist")
//      powtex_new->Draw("d_spacing_c>>dspc(3500,0,7)","cweight","HIST")
//      powtex_new->Draw("d_spacing_c>>dspc(3500,0,7)","cweight*(nsumo==3)","ehistsame")
//      powtex_new->Draw("twotheta_c:lambda_c>>test1(1000,0,10,200,0,200)","cweight","colz")
//      powtex_new->Draw("twotheta:lambda>>test(1000,0,10,200,0,200)","nweight","colz")
//      powtex_new->Draw("phi_c:twotheta_c>>tt(180,0,180,180,-90,90)","cweight","colz");
//		biosample:
//      powtex_new->Draw("twotheta:phi>>tt(720,-180,180,360,0,180)","nweight","colz"); 
//		powtex_new->Draw("sqrt(lambda*lambda-2*log(cos(twotheta/2*TMath::Pi()/180))):d_spacing>>tt(5000,0,5,5000,0,5)","ndetector==7 && nsector==2 ","colz")
//      powtex_new->Draw("ntof>>test(1000,0,100)","cweight","ehist")
//      powtex_new->Draw("lambda>>test(1000,0,10)","cweight","ehist")
//		powtex_new->Draw("nposz:nposx:nposy")
//		powtex_new->Draw("nposx:nposy")
//		powtex_new->Draw("nposx:nposz")
//		powtex_new->Draw("nstrip:nwire")
//		powtex_new->Draw("nposy:nposx")
//		powtex_new->Draw("nvoxel_x:nvoxel_z","","same")
//		powtex_new->Draw("nvoxel_y:nvoxel_z","","same")
//      powtex_new->Draw("phi_c:twotheta_c>>tt(1800,0,180,100,-50,50)","cweight","colz")
//		powtex_new->Draw("phi>>tt(2000,-10,20)","nsumo==5")
//		powtex_new->Draw("lambda_c-lambda>>tt(1000,-0.01,0.01)","cweight")
//      powtex_new->Draw("twotheta_c-twotheta>>tt(1000,-1,1)","cweight")
//      powtex_new->Draw("rad_c-rad>>tt(500,-25,25)","cweight")
//      powtex_new->Draw("sin(twotheta_c/2*3.1415/180)-sin(twotheta/2*3.1415/180)>>tt(2000,-0.01,0.01)","cweight")
//      powtex_new->Draw("d_spacing_c-d_spacing>>tt(2000,-0.05,0.05)","cweight")



}

// Entry point matching this macro filename for ROOT auto-execution.
void analysis_powtex()
{
	analysis();
}
