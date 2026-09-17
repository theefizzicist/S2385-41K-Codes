/*
	Use for basic simulation summary plots
*/

// add SimIRIS include directory to include path
R__ADD_INCLUDE_PATH(/home/keilah/keilah/SimIRIS/include)

#include <TROOT.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TH1.h>
#include <TH2.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>

#include "CsIHit.h"
#include "YYHit.h"
#include "S3Hit.h"
#include "IDet.h"
#include "PTrack.h"

#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

R__LOAD_LIBRARY(/home/keilah/keilah/SimIRIS/lib/libSimEvent.so);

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

void PlotLoop(std::string infilename, std::unordered_map<std::string, TH1*>& map, std::string hprefix)
{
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
	std::string name;
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		//store energies
		auto ydE = (*detReader)->TYdEnergy;
		auto csiE = (*detReader)->TCsI1Energy;
		auto sd1E = (*detReader)->TSd1sEnergy;
		auto sd2E = (*detReader)->TSd2sEnergy;
		//store angles
		auto ydT = (*detReader)->TYdTheta;
		auto sd1T = (*detReader)->TSd1Theta;

		//make histograms
		for(size_t i=0; i<ydE.size(); i++)
		{
			name = hprefix+"_ydcsi";
			MyFill(map,name,"Yd-CsI particle ID;CsI Energy (MeV);Yd Energy (MeV)",100,0,40,64,0,20,csiE[i],ydE[i]);
			name = hprefix+"_ydET";
			MyFill(map,name,"Yd-CsI energy vs. theta;Theta (lab,deg);Yd+CsI Energy (MeV)",130,0,55,64,0,40,ydT[i],ydE[i]+csiE[i]);
		}
		for(size_t i=0; i<sd1E.size(); i++)
		{
			name = hprefix+"_sd1sd2";
			MyFill(map,name,"Sd1-Sd2 particle ID;Sd2s Energy (MeV);Sd1s Energy (MeV)",40,0,36,40,0,210,sd2E[i],sd1E[i]);
			name = hprefix+"_sdET";
			MyFill(map,name,"Sd1-Sd2 energy vs. theta;Theta (lab,deg);Sd1s+Sd2s Energy (MeV)",55,0,5,40,0,210,sd1T[i],sd1E[i]+sd2E[i]);
			//yd-s3 coincidences
			for(size_t j=0; j<ydE.size(); j++)
			{
				if(ydE[i]>0)
				{
					name = hprefix+"_sd1sd2_ydcoinc";
					MyFill(map,name,"Sd1-Sd2 particle ID;Sd2s Energy (MeV);Sd1s Energy (MeV)",40,0,36,40,0,210,sd2E[i],sd1E[i]);
					name = hprefix+"_sdET_ydcoinc";
					MyFill(map,name,"Sd1-Sd2 energy vs. theta;Theta (lab,deg);Sd1s+Sd2s Energy (MeV)",55,0,5,40,0,210,sd1T[i],sd1E[i]+sd2E[i]);
				}
			}
		}
		nloop++;
		//std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<"Finished"<<std::endl;
	infile->Close();
	delete infile;
}

void Run_MakePlots()
{
	bool debugFlag = false;
	//for MyFill & PlotLoop functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	std::string prefix;
	//input files
	std::string pa_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_pa_gs.root";
	std::string pp_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_pp_elastic.root";
	std::string paa_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_paa_gs.root";
	std::string Agtgt_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_AgAg_target.root";
	std::string Agnotgt_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_AgAg_notarget.root";
	//output file
	std::string out_filename = "/home/keilah/keilah/S2385_41K/Simulation/histo_sim.root";

	std::cout<<"Writing histograms to "<<out_filename<<std::endl;

	//create output file
	TFile* outputfile = TFile::Open(out_filename.c_str(),"RECREATE");
		
	//(p,a) loop
	prefix = "pa";
	PlotLoop(pa_filename, histMap, prefix);
	//(p,p) loop
	prefix = "pp";
	PlotLoop(pp_filename, histMap, prefix);
	//(p,2a) loop
	prefix = "paa";
	PlotLoop(paa_filename, histMap, prefix);
	//(Ag,Ag) w/o target loop
	prefix = "AgAg_notgt";
	PlotLoop(Agtgt_filename, histMap, prefix);
	//(Ag,Ag) w/ target loop
	prefix = "AgAg_tgt";
	PlotLoop(Agnotgt_filename, histMap, prefix);

	std::cout<<"\nDrawing..."<<endl;

	//plot Yd-CsI particle ID
	TCanvas *c1 = new TCanvas("c1");
	TLegend *l1 = new TLegend(0.75,0.75,0.88,0.88);
	//(p,a)
	name = "pa_ydcsi";
	auto iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c1->cd();
		l1->AddEntry(histo,"^{41}K(p,#alpha)","f");
		histo->Draw("scat");
	}
	//(p,p)
	name = "pp_ydcsi";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c1->cd();
		l1->AddEntry(histo,"^{41}K(p,p)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l1->Draw();
	outputfile->cd();
	c1->Write();
	c1->Close();

	//plot Sd1-Sd2 particle ID
	TCanvas *c2 = new TCanvas("c2");
	TLegend *l2 = new TLegend(0.75,0.75,0.88,0.88);
	//(p,a)
	name = "pa_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c2->cd();
		l2->AddEntry(histo,"^{41}K(p,#alpha)","f");
		histo->Draw("scat");
	}
	//(p,p)
	name = "pp_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c2->cd();
		l2->AddEntry(histo,"^{41}K(p,p)","f");
		histo->Draw("scat same");
	}
	//(p,2a)
	name = "paa_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(2);
		histo->SetFillColor(2);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c2->cd();
		l2->AddEntry(histo,"^{41}K(p,2#alpha)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l2->Draw();
	outputfile->cd();
	c2->Write();
	c2->Close();

	//plot Yd-CsI energy vs. angle
	TCanvas *c3 = new TCanvas("c3");
	TLegend *l3 = new TLegend(0.75,0.75,0.88,0.88);
	//(p,a)
	name = "pa_ydET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c3->cd();
		l3->AddEntry(histo,"^{41}K(p,#alpha)","f");
		histo->Draw("scat");
	}
	//(p,p)
	name = "pp_ydET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c3->cd();
		l3->AddEntry(histo,"^{41}K(p,p)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l3->Draw();
	outputfile->cd();
	c3->Write();
	c3->Close();

	//plot Yd-CsI energy vs. angle
	TCanvas *c4 = new TCanvas("c4");
	TLegend *l4 = new TLegend(0.75,0.75,0.88,0.88);
	//(p,a)
	name = "pa_sdET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c4->cd();
		l4->AddEntry(histo,"^{41}K(p,#alpha)","f");
		histo->Draw("scat");
	}
	//(p,p)
	name = "pp_sdET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c4->cd();
		l4->AddEntry(histo,"^{41}K(p,p)","f");
		histo->Draw("scat same");
	}
	//(p,2a)
	name = "paa_sdET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(2);
		histo->SetFillColor(2);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c4->cd();
		l4->AddEntry(histo,"^{41}K(p,2#alpha)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l4->Draw();
	outputfile->cd();
	c4->Write();
	c4->Close();

	//plot Yd-CsI particle ID for (Ag,Ag)
	TCanvas *c5 = new TCanvas("c5");
	TLegend *l5 = new TLegend(0.75,0.75,0.88,0.88);
	//(Ag,Ag) w/o tgt
	name = "AgAg_notgt_ydcsi";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c5->cd();
		l5->AddEntry(histo,"^{41}K(Ag,Ag) w/o tgt","f");
		histo->Draw("scat");
	}
	//(Ag,Ag) w/ tgt
	name = "AgAg_tgt_ydcsi";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c5->cd();
		l5->AddEntry(histo,"^{41}K(Ag,Ag) w/ tgt","f");
		histo->Draw("scat same");
	}
	//finish & save
	l5->Draw();
	outputfile->cd();
	c5->Write();
	c5->Close();

	//plot Yd-CsI particle ID for (Ag,Ag)
	TCanvas *c6 = new TCanvas("c6");
	TLegend *l6 = new TLegend(0.75,0.75,0.88,0.88);
	//(Ag,Ag) w/o tgt
	name = "AgAg_notgt_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(1);
		histo->SetFillColor(1);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.4);
		c6->cd();
		l6->AddEntry(histo,"^{41}K(Ag,Ag) w/o tgt","f");
		histo->Draw("scat");
	}
	//(Ag,Ag) w/ tgt
	name = "AgAg_tgt_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(4);
		histo->SetFillColor(4);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c6->cd();
		l6->AddEntry(histo,"^{41}K(Ag,Ag) w/ tgt","f");
		histo->Draw("scat same");
	}
	//finish & save
	l6->Draw();
	outputfile->cd();
	c6->Write();
	c6->Close();

	//write histograms
	outputfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	outputfile->Close();
	delete outputfile;
}

// main function
void SimPlotter()
{
	Run_MakePlots();
}