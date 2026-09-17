/*
	Plotting uncalibrated pulser peak position & exporting to file

	Keilah Davis
	29 July 2026
*/

// add treeIRIS include directory to include path
R__ADD_INCLUDE_PATH(/home/keilah/keilah/treeIRIS/include)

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

R__LOAD_LIBRARY(/home/keilah/keilah/treeIRIS/lib/libTEvent.so);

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

void PlotLoop(int runNum, std::vector<float>& vRun, std::vector<float>& vYdChan, std::vector<float>& vPeak, bool debugFlag)//;std::unordered_map<std::string, TH1*>& map, float start, float stop)
{
	//variables for sprintf
	int n;
	char filename[100];
	//variables for MyFill function
	std::unordered_map<std::string, TH1*> histMap;

	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNum);
	std::cout<<"\n-> Processing data in "<<filename<<std::endl;

	//TODO: do I want histograms to persist? or delete when file is closed?
	//detach histograms from input directory
	//TH1::AddDirectory(false);

	//open file
	TFile* infile = TFile::Open(filename,"READ");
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

	//open output file
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/pulsers_tree%06d.txt", runNum);
	std::ofstream output(filename);
	//add header row
	output<<"ch\tpeak\n";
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
			//store in vectors
			vRun.push_back(runNum);
			vYdChan.push_back(i);
			vPeak.push_back(peak);
			//write to file
			output<<vYdChan.back()<<"\t"<<vPeak.back()<<"\n";
		}
	}
	//close outputfile
	output.close();

	std::cout<<"Completed PlotLoop() for run "<<runNum<<std::endl;
	if(debugFlag)std::cout<<"vRun.size() = "<<vRun.size()<<", vYdChan.size() = "<<vYdChan.size()<<", vPeak.size() = "<<vPeak.size()<<std::endl;
	infile->Close();
	delete infile;
}

void Run_Plotter()
{
	bool debugFlag = false;

	//output file
	std::string out_filename = "/home/keilah/keilah/S2385_41K/Calibrations/histo_pulser_raw.root";
	std::cout<<"Writing histograms to "<<out_filename<<std::endl;
	//create output file
	TFile* outputfile = TFile::Open(out_filename.c_str(),"RECREATE");

	//varibles for TGraph
	std::vector<float> vRun;
	std::vector<float> vYdChan;
	std::vector<float> vPeak;

	PlotLoop(12058,vRun,vYdChan,vPeak,debugFlag);
	PlotLoop(12140,vRun,vYdChan,vPeak,debugFlag);
	PlotLoop(12394,vRun,vYdChan,vPeak,debugFlag);
	PlotLoop(12396,vRun,vYdChan,vPeak,debugFlag);
	PlotLoop(12563,vRun,vYdChan,vPeak,debugFlag);

	std::cout<<"\nDrawing..."<<endl;

	//create & fill histogram
	TH2F* histo = new TH2F("h","graph title; run number; Yd Channel; Pulser ADC",506,12058,12564,128,0,128); //TODO: xbins should update with number of runs
	for(int i=0; i<vRun.size(); i++)
	{
		auto bin = histo->FindBin(vRun[i],vYdChan[i]);
		histo->SetBinContent(bin,vPeak[i]);
	}

	TCanvas *c1 = new TCanvas("c1");
	TGraph2D *g1 = new TGraph2D(vRun.size(),&(vRun[0]),&(vYdChan[0]),&(vPeak[0]));
	g1->SetTitle("graph title; run number; Yd Channel; Pulser ADC");
	c1->cd();
	g1->Draw("COLZ");
	g1->SetNpx(506); //TODO: bins should update with number of runs
	g1->SetNpy(128);
	//finish & save
	outputfile->cd();
	g1->Write();
	c1->Write();
	c1->Close();

	TCanvas *c2 = new TCanvas("c2");
	c2->cd();
	g1->Draw("PCOL");
	//finish & save
	outputfile->cd();
	c2->Write();
	c2->Close();

	TCanvas *c3 = new TCanvas("c3");
	c3->cd();
	g1->Draw("LINE");
	//finish & save
	outputfile->cd();
	c3->Write();
	c3->Close();

	//finish & save
	outputfile->cd();
	histo->Write();

	std::cout<<"\nFinished"<<std::endl;
	//write histograms
	outputfile->cd();
	//for(auto& iter : histMap)
	//	iter.second->Write();
	outputfile->Close();
	delete outputfile;	
}

// main function
void PulserPlotter()
{
	Run_Plotter();
}