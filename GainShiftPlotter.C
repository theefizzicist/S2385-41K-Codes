/*
	Plotting gain shift during alpha calibration run 12566

	Keilah Davis
	22 July 2026
*/

// add treeIRIS include directory to include path
R__ADD_INCLUDE_PATH(/home/jenn/keilah/treeIRIS/include)

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TH1.h>
#include <TH2.h>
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

void ChainFiles(std::string start, std::string stop)
{
	//variables for sprintf
	int n;
	char filename[100];

	//output file
	std::string outname = "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree012566_"+start+"-"+stop+".root";
	TFile* output = TFile::Open(outname.c_str(), "RECREATE");

	//vector of all segment numbers
	std::vector<int> runs;
	for(int i=std::stoi(start); i<=std::stoi(stop); i++)
	{
		runs.push_back(i); 
	}
	
	//loop over all files
	TChain* chainer = new TChain("Iris", "Iris");
	std::cout<<"Merging ROOT files..."<<std::endl;
	for(auto run : runs)
	{
		n = std::sprintf(filename, "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree012566_%03d.root", run);
		chainer->Add(filename);
		std::cout<<"Added file "<<filename<<std::endl;
	}

	std::cout<<"Performing merge to "<<outname<<"..."<<std::endl;
	chainer->Merge(output, 0, "fast");
	std::cout<<"Finished ChainFiles()"<<std::endl;
	
}

void PlotLoop(std::unordered_map<std::string, TH1*>& map, std::string start, std::string stop)
{
	std::string hsuffix = "seg"+start+"-"+stop;
	std::string infilename = "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree012566_"+start+"-"+stop+".root";
	std::cout<<"\nProcessing data in "<<infilename<<std::endl;

	//detach histograms from input directory
	TH1::AddDirectory(false);

	//open file
	TFile* infile = TFile::Open(infilename.c_str(),"READ");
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
			// 3 problem channels
			if(ydchan[i]==100)
			{
				name = "h_ch100_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==102)
			{
				name = "h_ch102_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==105)
			{
				name = "h_ch105_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			// other channels on same Yd sector 7
			if(ydchan[i]==99)
			{
				name = "h_ch099_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==108)
			{
				name = "h_ch108_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,850,1150,ydadc[i]);
			}
			// other channels on other Yd sectors
			if(ydchan[i]==10)
			{
				name = "h_ch010_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,850,1150,ydadc[i]);
			}
			if(ydchan[i]==25)
			{
				name = "h_ch025_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,850,1150,ydadc[i]);
			}
			if(ydchan[i]==35)
			{
				name = "h_ch035_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==50)
			{
				name = "h_ch050_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==70)
			{
				name = "h_ch070_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==85)
			{
				name = "h_ch085_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
			if(ydchan[i]==120)
			{
				name = "h_ch120_"+hsuffix;
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
		}
		nloop++;
		std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<"\nFinished PlotLoop()"<<std::endl;
	infile->Close();
	delete infile;
}

void Run_Plotter()
{
	bool chainFlag = false;
	bool debugFlag = false;
	//for MyFill & PlotLoop functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	std::string suffix;

	//output file
	std::string out_filename = "/home/jenn/keilah/S2385_41K/Calibrations/histo_tree012566_alphas_raw.root";
	std::cout<<"Writing histograms to "<<out_filename<<std::endl;
	//create output file
	TFile* outputfile = TFile::Open(out_filename.c_str(),"RECREATE");

	//chain & plot segments
	if(chainFlag)ChainFiles("000","064");
	PlotLoop(histMap,"000","064");

	if(chainFlag)ChainFiles("065","110");
	PlotLoop(histMap,"065","110");

	if(chainFlag)ChainFiles("111","114");
	PlotLoop(histMap,"111","114");

	std::cout<<"\nDrawing..."<<endl;

	//plot canvas 1: ch105
	TCanvas *c1 = new TCanvas("c1","Yd Channel 105");
	TLegend *l1 = new TLegend(0.70,0.70,0.88,0.88);
	//range 1
	name = "h_ch105_seg000-064";
	auto iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(1);
		c1->cd();
		l1->AddEntry(histo,"seg 000-064");
		histo->Draw();
	}
	//range 2
	name = "h_ch105_seg065-110";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(4);
		c1->cd();
		l1->AddEntry(histo,"seg 065-110");
		histo->Draw("same");
	}
	//range 3
	name = "h_ch105_seg111-114";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(2);
		c1->cd();
		l1->AddEntry(histo,"seg 111-114");
		histo->Draw("same");
	}
	//finish & save
	l1->Draw();
	outputfile->cd();
	c1->Write();
	c1->Close();

	//plot canvas 2: ch102
	TCanvas *c2 = new TCanvas("c2","Yd Channel 102");
	TLegend *l2 = new TLegend(0.70,0.70,0.88,0.88);
	//range 1
	name = "h_ch102_seg000-064";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(1);
		c2->cd();
		l2->AddEntry(histo,"seg 000-064");
		histo->Draw();
	}
	//range 2
	name = "h_ch102_seg065-110";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(4);
		c2->cd();
		l2->AddEntry(histo,"seg 065-110");
		histo->Draw("same");
	}
	//range 3
	name = "h_ch102_seg111-114";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(2);
		c2->cd();
		l2->AddEntry(histo,"seg 111-114");
		histo->Draw("same");
	}
	//finish & save
	l2->Draw();
	outputfile->cd();
	c2->Write();
	c2->Close();

	//plot canvas 3: ch100
	TCanvas *c3 = new TCanvas("c3","Yd Channel 100");
	TLegend *l3 = new TLegend(0.70,0.70,0.88,0.88);
	//range 1
	name = "h_ch100_seg000-064";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(1);
		c3->cd();
		l3->AddEntry(histo,"seg 000-064");
		histo->Draw();
	}
	//range 2
	name = "h_ch100_seg065-110";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(4);
		c3->cd();
		l3->AddEntry(histo,"seg 065-110");
		histo->Draw("same");
	}
	//range 3
	name = "h_ch100_seg111-114";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(2);
		c3->cd();
		l3->AddEntry(histo,"seg 111-114");
		histo->Draw("same");
	}
	//finish & save
	l3->Draw();
	outputfile->cd();
	c3->Write();
	c3->Close();

	//plot canvas 4: ch010
	TCanvas *c4 = new TCanvas("c4","Yd Channel 010");
	TLegend *l4 = new TLegend(0.70,0.70,0.88,0.88);
	//range 1
	name = "h_ch010_seg000-064";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(1);
		c4->cd();
		l4->AddEntry(histo,"seg 000-064");
		histo->Draw();
	}
	//range 2
	name = "h_ch010_seg065-110";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(4);
		c4->cd();
		l4->AddEntry(histo,"seg 065-110");
		histo->Draw("same");
	}
	//range 3
	name = "h_ch010_seg111-114";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetLineColor(2);
		c4->cd();
		l4->AddEntry(histo,"seg 111-114");
		histo->Draw("same");
	}
	//finish & save
	l4->Draw();
	outputfile->cd();
	c4->Write();
	c4->Close();

	std::cout<<"\nFinished"<<std::endl;
	//write histograms
	outputfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	outputfile->Close();
	delete outputfile;	
}

// main function
void GainShiftPlotter()
{
	Run_Plotter();
}