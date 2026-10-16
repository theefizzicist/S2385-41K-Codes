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

// newIris
#include "IDet.h"
#include "IScaler.h"
#include "geometry.h"
#include "runDepPar.h"
#include "nucleus.h"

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
		TH1F* histo = new TH1F(name.c_str(), title.c_str(), bins, min, max);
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
		TH2F* histo = new TH2F(name.c_str(), title.c_str(), binsx, minx, maxx, binsy, miny, maxy);
		histo->Fill(valuex, valuey);
		map[name] = histo;
	}
}

// function for alpha calibration
void CalibrateAlpha(std::string det, int gain, int runNumber, double xlow=1200, double xhigh=1600)
{
	std::cout<<"\nRunning CalibrateAlpha()..."<<std::endl;
	std::cout<<"DETECTOR: "<<det<<"\nGAIN: "<<gain<<"\nRUN: "<<runNumber<<std::endl;

	//variables for sprintf
	int n;
	char filename[100];
	//format input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNumber);	
	//open file
	TFile* infile = TFile::Open(filename,"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::cout<<"ERROR: Could not find file "<<filename<<". Exiting...\n"<<std::endl;
		delete infile;
		return;
	}
	std::cout<<"\nProcessing data in "<<filename<<std::endl;

	std::string energyBranch, channelBranch;
	if(det=="sd1s")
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
		std::cout<<"ERROR: Unknown detector type. Exiting...\n"<<std::endl;
		return;
	}

	//format output filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/log_calib_%s_gain%d_tree%06d.root", det.c_str(),gain,runNumber);
	std::cout<<"Writing histograms to "<<filename<<std::endl;
	//create output file
	TFile* logfile = TFile::Open(filename,"RECREATE");

	std::vector<double> energies = {5.1549,5.48556,5.80477}; // MeV, alpha peaks
	double nbins = 4096; double minx = 0; double maxx = 4096; // specs for 1D plots

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<int> rawADC(*reader, energyBranch.c_str());
	TTreeReaderArray<int> localChannel(*reader, channelBranch.c_str());

	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	//for analysis
	TSpectrum tspec;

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

	//TODO: use same functions to generate catima dedx files and calculate eloss through layers
	//TODO: use same configuration files for detector thicknesses & positions? 
	//will help when calibrating with real data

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
			std::cout<<"WARNING: TSpectrum found "<<tspec.GetNPeaks()<<" peaks instead of 3 for "<<title<<std::endl;
			//TODO: need to modify output somehow
		}

		//TODO: do fitting with found peaks & expected energies

		logfile->cd();
		//create channel subdirectory
		TDirectory *chanDir = logfile->mkdir(title.c_str());
		chanDir->cd();
		//write histogram
		histo->Write("foundPeaks");
	}
	logfile->Close();
	infile->Close();
	delete infile;
	delete logfile;

	std::cout<<"\nFinished CalibrateAlpha()!"<<std::endl;

}

// function for (Ag,Ag) elastic scattering calibration
void CalibrateAg()
{
	std::cout<<"\nRunning CalibrateAg()..."<<std::endl;
	//
	std::cout<<"\nFinished CalibrateAg()!"<<std::endl;
}

void CalibrateS3()
{
	CalibrateAlpha("sd1r",15,12566,500,1000);
}