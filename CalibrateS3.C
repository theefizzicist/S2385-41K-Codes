/*
	Calibrating S3 with ROOT macro and newIRIS shared libraries.

	Keilah Davis
	14 October 2026
*/

// add newIris directories to include path
R__ADD_INCLUDE_PATH(/home/keilah/keilah/newIris/src/core)
R__ADD_INCLUDE_PATH(/home/keilah/keilah/newIris/src/eloss)
R__ADD_INCLUDE_PATH(/home/keilah/keilah/newIris/src/configuration)

// ROOT
#include <TROOT.h>
//#include <TChain.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <TDirectory.h>
#include <TSpectrum.h>
#include <TMath.h>

// newIris
#include "geometry.h"
#include "nucleus.h"
#include "eloss.h"

// C++
#include <fstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

// load newIris libraries for function implementations
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISCore.so);
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISELoss.so);
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISConfig.so);

// helper functions for creating/filling histograms
void MyFill(std::unordered_map<std::string, TH1*>& map, const std::string& name, const std::string& title, int bins, double min, double max, double value)
{
	auto iter = map.find(name);
	if(iter != map.end())
		iter->second->Fill(value);
	else
	{
		TH1F* histo = new TH1F(name.data(), title.data(), bins, min, max);
		histo->Fill(value);
		map[name] = histo;
	}
}
void MyFill(std::unordered_map<std::string, TH1*>& map, const std::string& name, const std::string& title, int binsx, double minx, double maxx, int binsy, double miny, double maxy, double valuex, double valuey)
{
	auto iter = map.find(name);
	if(iter != map.end())
		iter->second->Fill(valuex, valuey);
	else
	{
		TH2F* histo = new TH2F(name.data(), title.data(), binsx, minx, maxx, binsy, miny, maxy);
		histo->Fill(valuex, valuey);
		map[name] = histo;
	}
}

// function for alpha calibration
void CalibrateAlpha(std::string geoFile, double sourceZ, std::string det, int gain, int runNumber, double xlow=1200, double xhigh=1600)
{
	std::printf("\nRunning CalibrateAlpha()...\n");
	std::printf("DETECTOR: %s\nGAIN: %i\nRUN: %i\n",det.data(),gain,runNumber);

	//variables for sprintf
	int n;
	char filename[100];
	//format input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNumber);	
	//open file
	TFile* infile = TFile::Open(filename,"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::printf("ERROR: Could not find file %s. Exiting...\n",filename);
		delete infile;
		return;
	}
	std::printf("\nProcessing data in %s\n",filename);

	std::string energyBranch, channelBranch;
	if(det=="sd1s") //TODO: really the rings and sectors should be calibrated together; not independent variables...
	{
		energyBranch = "det.TSd1sADC";
		channelBranch = "det.TSd1sChannel";
	}
	else if(det=="sd1r")
	{
		energyBranch = "det.TSd1rADC";
		channelBranch = "det.TSd1rChannel";
	}
	else if(det=="sd2s")
	{
		energyBranch = "det.TSd2sADC";
		channelBranch = "det.TSd2sChannel";
	}
	else if(det=="sd2r")
	{
		energyBranch = "det.TSd2rADC";
		channelBranch = "det.TSd2rChannel";
	}
	else
	{
		std::printf("ERROR: Unknown detector type. Exiting...\n");
		return;
	}

	//format log output filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/log_calib_%s_gain%d_tree%06d.root", det.data(),gain,runNumber);
	std::printf("Writing histograms to %s\n",filename);
	//create output file
	TFile* logfile = TFile::Open(filename,"RECREATE");

	//format calibration output filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%s_gain%d_tree%06d.txt", det.data(),gain,runNumber);
	std::printf("Writing gains to %s\n",filename);

	//some variables
	std::vector<double> alphaEnergy = {5.1549,5.48556,5.80477}; // MeV, alpha peaks
	double nbins = 4096; double minx = 0; double maxx = 4096; // specs for 1D plots
	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	//for analysis
	nucleus alpha;
	geometry geo;
	TSpectrum tspec;
	double distance, radius, theta;
	double thickness, E, dE;
	int nRings = 24; int nSectors = 32;
	std::vector<double> tempVec;
	std::vector<std::vector<double>> measuredEnergy; //for each ring

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<int> rawADC(*reader, energyBranch.data());
	TTreeReaderArray<int> localChannel(*reader, channelBranch.data());

	std::printf("\nGenerating raw histograms...\n");
	
	//loop over all entries
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		for(size_t i=0; i<rawADC.GetSize(); i++)
		{
			name = "channel_"+std::to_string(localChannel[i]);
			MyFill(histMap,name,";raw signal",nbins,minx,maxx,rawADC[i]);
		}
	}

	std::printf("\nCalculating expected alpha energies...\n");
	
	//use newIris geometry file for positions
	geo.ReadGeometry(geoFile);
	//also print source position
	std::printf("\nSOURCE POSITION = %f\n",sourceZ);
	if(det=="sd1s" || det=="sd1r")
	{
		distance = geo.Sd1Distance - sourceZ; // mm
		thickness = geo.Sd1Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}
	else if(det=="sd2s" || det=="sd2r")
	{
		distance = geo.Sd2Distance - sourceZ; // mm
		thickness = geo.Sd2Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}

	//generate catima dedx files
	alpha.getInfo("/home/keilah/keilah/newIris/",2,2);
	alpha.Print();
	alpha.EL.makeCatimaTables(alpha.A,alpha.Z,geo.MFoil,geo.MTgt,alpha.mass);
	
	//calculate eloss for each ring
	for(int i=0; i<nRings; i++)
	{
		//start with radius at center of each ring
		radius = geo.SdInnerRadius+(i+0.5)*(geo.SdOuterRadius-geo.SdInnerRadius)/nRings;
		//then calculate angle (radians)
		theta = std::atan(radius/distance);
		std::printf("Ring %d: radius = %.2f mm, distance = %.2f mm, theta = %.2f deg\n",i,radius,distance,theta*TMath::RadToDeg());
		//clear temporary storage
		tempVec.clear();
		for(int j=0; j<alphaEnergy.size(); j++)//loop over alpha peaks
		{
			//reset energies
			dE = 0.;
			E = alphaEnergy[j];

			//use eloss function from S3Hit.cxx
			E -= eloss(alpha, 13. / 27., E, 0.1 * 2.702 * 1.5 / std::cos(theta), IrisMaterial::Al);  // first metal
			E -= eloss(alpha, 30. / 60., E, 0.1 * 2.65 * 3.5 / std::cos(theta), IrisMaterial::SiO2); // SiO2
			E -= eloss(alpha, 13. / 27., E, 0.1 * 2.702 * 0.3 / std::cos(theta), IrisMaterial::Al);  // second metal
			E -= eloss(alpha, 5. / 10., E, 0.1 * 2.3502 * 0.5 / std::cos(theta), IrisMaterial::B);	  // boron junction implant
			dE = eloss(alpha, 14. / 28., E, thickness / std::cos(theta), IrisMaterial::Si);

			//store this dE
			tempVec.push_back(dE);
		}
		//store all 3 dE's
		measuredEnergy.push_back(tempVec);
		std::printf("alpha energies: %.2f, %.2f, %.2f MeV\n",measuredEnergy[i][0],measuredEnergy[i][1],measuredEnergy[i][2]);
	}

	std::printf("\nFinding & fitting peaks...\n");
	//TODO: linear fit for rings only (figure out sectors later)
	
	//analyze each histogram
	for(auto& iter : histMap)
	{
		//get histogram name
		auto title = iter.first;
		//get histogram
		auto histo = iter.second;

		//find peaks
		histo->GetXaxis()->SetRangeUser(xlow,xhigh);
		tspec.Search(histo);
		if(tspec.GetNPeaks() == 3)
		{
			//TODO: store peak positions somewhere
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks instead of 3 for %s\n",tspec.GetNPeaks(),title.data());
			//TODO: need to modify output somehow
		}

		//TODO: do fitting with found peaks & expected energies

		logfile->cd();
		//create channel subdirectory
		TDirectory *chanDir = logfile->mkdir(title.data());
		chanDir->cd();
		//write histogram
		histo->Write("foundPeaks");
	}
	logfile->Close();
	infile->Close();
	delete infile;
	delete logfile;

	std::printf("\nFinished CalibrateAlpha()!\n");

}

// function for (Ag,Ag) elastic scattering calibration
void CalibrateAg()
{
	std::printf("\nRunning CalibrateAg()...\n");
	//
	std::printf("\nFinished CalibrateAg()!\n");
}

void CalibrateS3()
{
	double sourceZ = 70.; //mm
	std::string geometryFile = "/home/keilah/keilah/S2385_41K/Simulation/ConfigFiles_new/geometry.txt";
	
	CalibrateAlpha(geometryFile,sourceZ,"sd1r",15,12566,500,1000);
}