/*
	Plotting pulser peak position over time for uncalibrated data

	Keilah Davis
	29 July 2026
*/

//what do i want here??
//need to get ydadc with highest bin count for each ydchannel
//must make hisogram first
//then go through all histograms
//pushback to 3 vectors each time
//plot as TGraph2D

// add treeIRIS include directory to include path
R__ADD_INCLUDE_PATH(/home/jenn/keilah/treeIRIS/include)

#include <TROOT.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
#include <TGraph2D.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include "IDet.h"
#include "IScaler.h"

#include <fstream>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

R__LOAD_LIBRARY(/home/jenn/keilah/treeIRIS/lib/libTEvent.so);

//TODO: haven't started yet. all functions are placeholders...

// helper functions for creating/filling histograms //TODO: delete MyFill functions?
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

void PlotLoop(float runNum, std::vector<float> runNumVec, std::vector<float> ydChanVec, std::vector<float> peakVec)//;std::unordered_map<std::string, TH1*>& map, float start, float stop)
{
	//variables for sprintf
	int n;
	char filename[100];
	//variables for MyFill function
	std::unordered_map<std::string, TH1*> histMap;

	n = std::sprintf(filename, "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNum);
	std::cout<<"\n-> Processing data in "<<filename<<std::endl;

	//TODO: do I want histograms to persist? or delete when file is closed?
	//detach histograms from input directory
	//TH1::AddDirectory(false);

	//open file
	TFile* infile = TFile::Open(filename.c_str(),"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::cout<<"ERROR: Could not find file "<<infile<<". Skipping.\n"<<std::endl;
		delete infile;
		return;
	}
	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderValue<IDet>* detReader = new TTreeReaderValue<IDet>(*reader, "det");

	//loop over all entries
	std::string name, title;
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		//store values
		auto ydadc = (*detReader)->TYdADC;
		auto ydchan = (*detReader)->TYdChannel;

		//make histograms
		for(size_t i=0; i<ydadc.size(); i++)
		{
			name = "channel_"+std::to_string(ydchan[i]);
			MyFill(histMap,name,"",4096,0,4096,ydadc[i]);
		}
		nloop++;
		std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<std::endl;

	//loop over all histograms
	for(int i=0; i<128; i++)
	{
		name = "channel_"+std::to_string(i);
		auto iter = histMap.find(name);
		if(iter != histMap.end())
		{
			auto histo = iter->second;
			//get bin with max content
			auto maxbin = histo->GetMaximumBin();
			//get bin location
			//auto peak = histo->GetXaxis()->GetBinCenter(maxbin); 
			auto peak = histo->GetXaxis()->GetBinLowEdge(maxbin);
			runNumVec.push_back(runNum);
			ydChanVec.push_back(i);
			peakVec.push_back(peak);
		}
	}

	std::cout<<"\nCompleted PlotLoop() for run "<<runNum<<std::endl;
	infile->Close();
	delete infile;
}

void Run_Plotter()
{
	bool debugFlag = false;

	//output file
	std::string out_filename = "/home/jenn/keilah/S2385_41K/Calibrations/histo_tree012566_alphas_raw.root";
	std::cout<<"Writing histograms to "<<out_filename<<std::endl;
	//create output file
	TFile* outputfile = TFile::Open(out_filename.c_str(),"RECREATE");

	//varibles for TGraph
	std::vector<float> runNumVec;
	std::vector<float> ydChanVec;
	std::vector<float> peakVec;

	PlotLoop(12058,runNumVec,ydChanVec,peakVec);
	PlotLoop(12394,runNumVec,ydChanVec,peakVec);
	PlotLoop(12396,runNumVec,ydChanVec,peakVec);
	PlotLoop(12563,runNumVec,ydChanVec,peakVec);

	std::cout<<"\nDrawing..."<<endl;

	TCanvas *c1 = new TCanvas("c1");
	TGraph2D *g1 = new TGraph2D(runNumVec.size(),&(runNumVec[0]),&(ydChanVec[0]),&(peakVec[0]));
	g1->SetTitle("graph title; xlabel; ylabel; zlabel");
	c1->cd();
	g1->Draw("COLZ");
	//finish & save
	outputfile->cd();
	g1->Write();
	c1->Write();
	c1->Close();

	std::cout<<"\nFinished"<<std::endl;
	//write histograms
	outputfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	outputfile->Close();
	delete outputfile;	
}

// main function
void PulserPlotter()
{
	Run_Plotter();
}