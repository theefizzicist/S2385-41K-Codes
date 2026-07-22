/*
	Plotting gain shift during alpha calibration run 12566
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
//#include "TStyle.h"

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
void MyFill(std::unordered_map<std::string, TH2*>& map, const std::string& name, const std::string& title, int binsx, double minx, double maxx, int binsy, double miny, double maxy, double valuex, double valuey)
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

void PlotLoop(int seg, std::unordered_map<std::string, TH1*>& map, std::string hprefix)
{
	std::string infilename = "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree012566_"+std::to_string(seg)+".root";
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
		for(size_t i=0; i<sd1E.size(); i++)
		{
			if(ydchan[i]==105)
			{
				name = hprefix+"_ch105";
				//title = hprefix+"";
				MyFill(map,name,";Yd ADC",300,950,1250,ydadc[i]);
			}
		}
		nloop++;
		//std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<"Finished"<<std::endl;
	infile->Close();
	delete infile;
}

void Run_Plotter()
{
	bool debugFlag = false;
	//for MyFill & PlotLoop functions
	std::string name, hprefix;
	std::unordered_map<std::string, TH2*> histMap;

	//filenames
	std::string input_filename = "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree0"+std::to_string(runNumber)+".root"; //TODO: format string instead of assuming form? it's fine now since all run numbers have same # of digits
	std::string output_filename = "/home/jenn/keilah/S2385_41K/Calibrations/pedestals_tree0"+std::to_string(runNumber)+".root";
	std::string outtxt_filename = "/home/jenn/keilah/S2385_41K/Calibrations/pedestals_tree0"+std::to_string(runNumber)+".txt";

	std::cout<<"\nProcessing data in "<<input_filename<<std::endl;
	std::cout<<"Writing pedestals to "<<output_filename<<std::endl;

	//input file
	TFile* infile = TFile::Open(input_filename.c_str(),"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::cout<<"\nERROR: Could not find file "<<infile<<". Skipping.\n"<<std::endl;
		delete infile;
		return;
	}
	//output file
	TFile* outfile = TFile::Open(output_filename.c_str(),"RECREATE");

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderValue<IDet>* detReader = new TTreeReaderValue<IDet>(*reader, "det");

	//loop over all entries
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		//store raw energy
		auto ydADC = (*detReader)->TYdADC;
		auto csiADC = (*detReader)->TCsI1ADC;
		auto sd1sADC = (*detReader)->TSd1sADC;
		auto sd1rADC = (*detReader)->TSd1rADC;
		auto sd2sADC = (*detReader)->TSd2sADC;
		auto sd2rADC = (*detReader)->TSd2rADC;
		auto ssbADC = (*detReader)->TSSBADC;
		//store channel
		auto ydChan = (*detReader)->TYdChannel;
		auto csiChan = (*detReader)->TCsI1Channel;
		auto sd1sChan = (*detReader)->TSd1sChannel;
		auto sd1rChan = (*detReader)->TSd1rChannel;
		auto sd2sChan = (*detReader)->TSd2sChannel;
		auto sd2rChan = (*detReader)->TSd2rChannel;


		// plot ADC vs. channel number
		for(size_t i=0; i<ydADC.size(); i++)
		{
			name = "h_yd_adc_vs_chan";
			MyFill(histMap,name,"Yd ADC pedestal vs. channel;Yd Channel;Yd ADC",128,0,128,40,0,40,ydChan[i],ydADC[i]);
		}
		for(size_t i=0; i<csiADC.size(); i++)
		{
			name = "h_csi_adc_vs_chan";
			MyFill(histMap,name,"CsI1 ADC pedestal vs. channel;CsI1 Channel;CsI1 ADC",16,0,16,60,0,60,csiChan[i],csiADC[i]);
		}
		for(size_t i=0; i<sd1sADC.size(); i++)
		{
			name = "h_sd1s_adc_vs_chan";
			MyFill(histMap,name,"Sd1s ADC pedestal vs. channel;Sd1s Channel;Sd1s ADC",32,0,32,40,0,40,sd1sChan[i],sd1sADC[i]);
		}
		for(size_t i=0; i<sd1rADC.size(); i++)
		{
			name = "h_sd1r_adc_vs_chan";
			MyFill(histMap,name,"Sd1r ADC pedestal vs. channel;Sd1r Channel;Sd1r ADC",24,0,24,40,0,40,sd1rChan[i],sd1rADC[i]);
		}
		for(size_t i=0; i<sd2sADC.size(); i++)
		{
			name = "h_sd2s_adc_vs_chan";
			MyFill(histMap,name,"Sd2s ADC pedestal vs. channel;Sd2s Channel;Sd2s ADC",32,0,32,40,0,40,sd2sChan[i],sd2sADC[i]);
		}
		for(size_t i=0; i<sd2rADC.size(); i++)
		{
			name = "h_sd2r_adc_vs_chan";
			MyFill(histMap,name,"Sd2r ADC pedestal vs. channel;Sd2r Channel;Sd2r ADC",24,0,24,40,0,40,sd2rChan[i],sd2rADC[i]);
		}
		//only one channel
		//name = "h_ssb_adc";
		//MyFill(histMap,name,"SSB ADC pedestal vs. channel;SSB Channel;SSB ADC",40,0,40,ssbADC);

		//nloop++;
		//std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<"Done: ADC vs. channel histograms"<<std::endl;

	// TODO: clean up comments
	// use TSpectrum to find peak (maybe give some min and max search range or reasonable starting value)
	// first look at peak center (bin) vs. fit center and pick the more reasonable
	// (maybe output both to start and ask for feedback on which is more reasonable and how much it actually matters)
	// (also what fit? start with gaussian...)
	TH1D *hProj;
	const int nchan = 128; //number of channsl (128 for yd)
	int shiftchan = 192;
	double chanNum[nchan];
	double pedestal[nchan]; //mean
	double sigma[nchan]; //sigma (std. dev.)
	std::string cname, ctitle;

	//find yd histogram
	name = "h_yd_adc_vs_chan";
	auto iter = histMap.find(name);
	auto histo = iter->second;
	//TH2F* histo = iter->second;
	//auto wronghisto = iter->second;
	//TH2* histo = wronghisto->Clone();
	//TH2F* histo;
	//histo->Add(wronghisto);
	//loop over all channels for that detector
	for(int i=0; i<128; i++)
	{
		/*
		 * Yd channels 0-127 -> 192-319
		 * histogram bin = i+1
		 * global channel = i+192
		 */
		cname = "c_yd_"+std::to_string(i);
		ctitle = "pedestal: Yd channel "+std::to_string(i)+", global chan "+std::to_string(i+192);
		TCanvas *canvas = new TCanvas(cname.c_str(),ctitle.c_str());
		canvas->cd();
		//get the Y projection of one bin
		hProj = histo->ProjectionY("",i+1,i+1);
		hProj->SetTitle(ctitle.c_str());
		//fit the projection with a gaussian
		TFitResultPtr thisfit = hProj->Fit("gaus","SQ"); //S: save fit, L: log likelihood, Q: don't print fit
		gStyle->SetOptFit(1); //TODO: why fit not shown on all canvases?
		outfile->cd();
		canvas->Write();
		canvas->Close();

		//fill arrays with fit parameters & shift channel number to correct starting value
		int fitstatus = thisfit; //status = 0 if the fit is OK
		if(!fitstatus)
		{
			chanNum[i] = i+192;
			pedestal[i] = thisfit->Parameter(1);
			//sigma[i] = thisfit->Parameter(2);
		}
		else
		{
			chanNum[i] = i+192;
			pedestal[i] = -100.;
			//sigma[i] = -100.;
		}
	}
	std::cout<<"Done: Fitting projections"<<std::endl;

	// output to text file: 2 columns with channel number and peak center
	std::ofstream output(outtxt_filename);
	if (!output.is_open())
	{
	    std::cerr<<"\nUnable to open file "<<outtxt_filename<<std::endl;
	    return;
	}
	output << "ch\tpedestal\n";
	for(int i=0; i<128; i++)
	{
		output << chanNum[i] << "\t" << pedestal[i] << "\n";
	}
	output.close();
	std::cout<<"Done: Write pedestals to file"<<std::endl;

	std::cout<<"\nFinished"<<std::endl;
	//write histograms
	infile->Close();
	outfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	outfile->Close();

	delete infile;
	delete outfile;	
}

// main function
void GainShiftPlotter()
{
	Run_Plotter();
}