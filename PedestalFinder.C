/*
	Find pedestal position from treeiris file
*/

// add treeIRIS include directory to include path
R__ADD_INCLUDE_PATH(/home/jenn/keilah/treeIRIS/include)

#include <TROOT.h>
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
// only allowing TH2 objects for now; ProjectionY member function fails if TH1*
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

// get peak center from fit (gaussian for now...)
void FitLoop(TFile* output, std::unordered_map<std::string, TH2*>& hMap, std::vector<double>& chanVec, std::vector<double>& pedestalVec, std::vector<double>& sigmaVec, std::string detector, int nchan, int shiftchan)
{
	//variables
	TH1D *hProj;
	std::string name, cname, ctitle;
	std::vector<double> tempChanNum(nchan);
	std::vector<double> tempPedestal(nchan);
	std::vector<double> tempSigma(nchan);
	//find histogram
	name = "h_"+detector+"_adc_vs_chan";
	auto iter = hMap.find(name);
	if(iter==hMap.end())
	{
		std::cout<<"\n ERROR: cannot find histogram with name: "<<name<<std::endl;
		return;
	}
	auto histo = iter->second;

	//loop over all channels
	for(int i=0; i<nchan; i++)
	{
		/*
		 * histogram bin = i+1
		 * global channel = i+shiftchan
		 */
		cname = "c_"+detector+"_"+std::to_string(i);
		ctitle = "pedestal: "+detector+" channel "+std::to_string(i)+", global chan "+std::to_string(i+shiftchan);
		TCanvas *canvas = new TCanvas(cname.c_str(),ctitle.c_str()); //TODO: option to not open hundreds of canvases?
		canvas->cd();
		//get the Y projection of one bin
		hProj = histo->ProjectionY("",i+1,i+1);
		hProj->SetTitle(ctitle.c_str());
		//fit the projection with a gaussian
		TFitResultPtr thisfit = hProj->Fit("gaus","SQ"); //S: save fit, L: log likelihood, Q: don't print fit
		gStyle->SetOptFit(1); //TODO: why fit not shown on all canvases?
		output->cd(); //START HERE: how to handle this? make a map or object to store canvases and write them all at the end??
		canvas->Write();
		canvas->Close();

		//fill arrays with fit parameters & shift channel number to correct starting value
		int fitstatus = thisfit; //status = 0 if the fit is OK
		if(!fitstatus)
		{
			tempChanNum[i] = i+shiftchan;
			tempPedestal[i] = thisfit->Parameter(1);
			//tempSigma[i] = thisfit->Parameter(2);
		}
		else
		{
			tempChanNum[i] = i+shiftchan;
			tempPedestal[i] = -100.;
			//tempSigma[i] = -100.;
		}
	}
	//fill storage vectors
	chanVec.insert(chanVec.end(), tempChanNum.begin(), tempChanNum.end());
	pedestalVec.insert(pedestalVec.end(), tempPedestal.begin(), tempPedestal.end());
	//sigmaVec.insert(sigmaVec.end(), tempSigma.begin(), tempSigma.end());
}

void Run_Finder(int runNumber)
{
	bool debugFlag = false;
	//for MyFill & PlotLoop functions
	std::string name;
	std::unordered_map<std::string, TH2*> histMap;

	//filenames
	std::string input_filename = "/home/jenn/keilah/S2385_41K/WorkingData/uncalibrated/tree0"+std::to_string(runNumber)+".root"; //TODO: format string instead of assuming form? it's fine now since all run numbers have same # of digits
	std::string output_filename = "/home/jenn/keilah/S2385_41K/Calibrations/pedestals_tree0"+std::to_string(runNumber)+".root";
	std::string outtxt_filename = "/home/jenn/keilah/S2385_41K/Calibrations/pedestals_tree0"+std::to_string(runNumber)+".txt";

	std::cout<<"\nProcessing data in "<<input_filename<<std::endl;
	std::cout<<"Writing pedestals to "<<output_filename<<"\n"<<std::endl;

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
		auto csi1ADC = (*detReader)->TCsI1ADC;
		auto csi2ADC = (*detReader)->TCsI2ADC;
		auto sd1sADC = (*detReader)->TSd1sADC;
		auto sd1rADC = (*detReader)->TSd1rADC;
		auto sd2sADC = (*detReader)->TSd2sADC;
		auto sd2rADC = (*detReader)->TSd2rADC;
		auto ssbADC = (*detReader)->TSSBADC;
		//store channel
		auto ydChan = (*detReader)->TYdChannel;
		auto csi1Chan = (*detReader)->TCsI1Channel;
		auto csi2Chan = (*detReader)->TCsI2Channel;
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
		for(size_t i=0; i<csi1ADC.size(); i++)
		{
			name = "h_csi1_adc_vs_chan";
			MyFill(histMap,name,"CsI1 ADC pedestal vs. channel;CsI1 Channel;CsI1 ADC",16,0,16,60,0,60,csi1Chan[i],csi1ADC[i]);
		}
		for(size_t i=0; i<csi2ADC.size(); i++)
		{
			name = "h_csi2_adc_vs_chan";
			MyFill(histMap,name,"CsI2 ADC pedestal vs. channel;CsI2 Channel;CsI2 ADC",16,0,16,60,0,60,csi2Chan[i],csi2ADC[i]);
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
		//TODO: make it 2D plot for simplicity??
		//name = "h_ssb_adc";
		//MyFill(histMap,name,"SSB ADC pedestal vs. channel;SSB Channel;SSB ADC",40,0,40,ssbADC);

		//nloop++;
		//std::cout<<"Event "<<nloop<<" of "<<nevents<<" complete\r"<<std::flush;
	}
	std::cout<<"Done: ADC vs. channel histograms"<<std::endl;

	// TODO: clean up comments
	//vectors for output txt file
	std::vector<double> chanNum; //global chanel
	std::vector<double> pedestal; //mean
	std::vector<double> sigma; //sigma (std. dev.)

	/* KEY: detector, nchan, shiftchan
	 * csi1 channels 0-15 -> 32-47
	 * csi2 channels 0-15 -> 48-63
	 * sd2r channels 0-23 -> 64-87
	 * sd2s channels 0-31 -> 96-127
	 * sd1r channels 0-23 -> 128-151
	 * sd1s channels 0-31 -> 160-191
	 * yd channels  0-127 -> 192-319
	 */
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"csi1",16,32);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"csi2",16,48);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"sd2r",24,64);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"sd2s",32,96);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"sd1r",24,128);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"sd1s",32,160);
	FitLoop(outfile,histMap,chanNum,pedestal,sigma,"yd",128,192);

	std::cout<<"Done: Fitting projections"<<std::endl;

	// output to text file: 2 columns with channel number and peak center
	std::ofstream outtxt(outtxt_filename);
	if (!outtxt.is_open())
	{
	    std::cerr<<"\nUnable to open file "<<outtxt_filename<<std::endl;
	    return;
	}
	outtxt << "ch\tpedestal\n";
	for(int i=0; i<chanNum.size(); i++)
	{
		outtxt << chanNum[i] << "\t" << pedestal[i] << "\n";
	}
	outtxt.close();
	std::cout<<"Done: Writing pedestals to file"<<std::endl;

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
void PedestalFinder(int runNum)
{
	Run_Finder(runNum);
}