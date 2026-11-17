/*
	Use for basic simulation summary plots
*/

#include <TROOT.h>
#include <TFile.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TH1.h>
#include <TH2.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>

#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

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
	TTreeReaderArray<double> ydE(*reader,"TYdEnergy");
	TTreeReaderArray<double> csiE(*reader,"TCsI1Energy");
	TTreeReaderArray<double> sd1E(*reader,"TSd1sEnergy");
	TTreeReaderArray<double> sd2E(*reader,"TSd2sEnergy");
	TTreeReaderArray<double> ydT(*reader,"TYdTheta");
	TTreeReaderArray<double> sd1T(*reader,"TSd1Theta");

	//loop over all entries
	std::string name;
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		//make histograms
		for(size_t i=0; i<ydE.GetSize(); i++)
		{
			name = hprefix+"_ydcsi";
			MyFill(map,name,"Yd-CsI particle ID;CsI Energy (MeV);Yd Energy (MeV)",100,0,40,64,0,20,csiE[i],ydE[i]);
			name = hprefix+"_ydET";
			MyFill(map,name,"Yd-CsI energy vs. theta;Theta (lab,deg);Yd+CsI Energy (MeV)",130,0,55,64,0,40,ydT[i],ydE[i]+csiE[i]);
		}
		for(size_t i=0; i<sd1E.GetSize(); i++)
		{
			name = hprefix+"_sd1sd2";
			MyFill(map,name,"Sd1-Sd2 particle ID;Sd2s Energy (MeV);Sd1s Energy (MeV)",40,0,36,40,0,210,sd2E[i],sd1E[i]);
			name = hprefix+"_sdET";
			MyFill(map,name,"Sd1-Sd2 energy vs. theta;Theta (lab,deg);Sd1s+Sd2s Energy (MeV)",55,0,5,40,0,210,sd1T[i],sd1E[i]+sd2E[i]);
			//yd-s3 coincidences
			for(size_t j=0; j<ydE.GetSize(); j++)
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
	std::string alphaDec_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_pa_9.01_alphaDecay.root";
	//output file
	std::string out_filename = "/home/keilah/keilah/S2385_41K/Simulation/histo_sim_alphaDecay.root";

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
	//(p,a)(a) w/ resonant alpha decay loop
	prefix = "paa_res";
	PlotLoop(alphaDec_filename, histMap, prefix);

	std::cout<<"\nDrawing..."<<endl;

	//plot Yd-CsI particle ID
	TCanvas *c1 = new TCanvas("c1");
	//TLegend *l1 = new TLegend(0.75,0.75,0.88,0.88);
	TLegend *l1 = new TLegend(0.73,0.32,0.88,0.55);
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
	TLegend *l2 = new TLegend(0.73,0.32,0.88,0.55);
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
	//(p,a)(a) w/ resonant alpha decay
	name = "paa_res_sd1sd2";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(3);
		histo->SetFillColor(3);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c2->cd();
		l2->AddEntry(histo,"^{41}K(p,#alpha)^{38}Ar*(#alpha)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l2->Draw();
	outputfile->cd();
	c2->Write();
	c2->Close();

	//plot Yd-CsI energy vs. angle
	TCanvas *c3 = new TCanvas("c3");
	TLegend *l3 = new TLegend(0.73,0.32,0.88,0.55);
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

	//plot Sd1-Sd2 energy vs. angle
	TCanvas *c4 = new TCanvas("c4");
	TLegend *l4 = new TLegend(0.73,0.32,0.88,0.55);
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
	//(p,a)(a) w/ resonant alpha decay
	name = "paa_res_sdET";
	iter = histMap.find(name);
	if(iter != histMap.end())
	{
		auto histo = iter->second;
		histo->SetMarkerColor(3);
		histo->SetFillColor(3);
		histo->SetMarkerStyle(20);
		histo->SetMarkerSize(0.3);
		c4->cd();
		l4->AddEntry(histo,"^{41}K(p,#alpha)^{38}Ar*(#alpha)","f");
		histo->Draw("scat same");
	}
	//finish & save
	l4->Draw();
	outputfile->cd();
	c4->Write();
	c4->Close();

	//plot Yd-CsI particle ID for (Ag,Ag)
	TCanvas *c5 = new TCanvas("c5");
	TLegend *l5 = new TLegend(0.73,0.32,0.88,0.55);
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
	TLegend *l6 = new TLegend(0.73,0.32,0.88,0.55);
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