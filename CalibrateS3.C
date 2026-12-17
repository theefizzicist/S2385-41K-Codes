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
#include <TGraph.h>
#include <TF1.h>

// newIris
#include "geometry.h"
#include "nucleus.h"
#include "eloss.h"

// C++
#include <cmath>
#include <fstream>
#include <string>
#include <vector>
#include <array>
#include <unordered_map>
#include <algorithm>

// load newIris libraries for function implementations
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISCore.so);
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISELoss.so);
R__LOAD_LIBRARY(/home/keilah/keilah/newIris/lib/libIRISConfig.so);

// sort conditions
static bool LowToHigh(const double& i, const double& j) //sorts lowest to highest
{
	return i < j;
}
static bool HighToLow(const double& i, const double& j) //sorts highest to lowest
{
	return i > j;
}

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
void CalibrateAlpha(std::string geoFile, double sourceZ, std::string det, int gain, int runNumber, double xlow=1200, double xhigh=1600, int width=25, int sigma=2)
{
	bool debugFlag = false;
	std::printf("\nRunning CalibrateAlpha()...\n");
	std::printf("DETECTOR: %s\nGAIN: %i\nRUN: %i\n",det.data(),gain,runNumber);

	//variables for sprintf
	int n;
	char filename[100],r_txtname[100],s_txtname[100];
	char r_chNum[10],s_chNum[10];
	//format input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNumber);	
	//open file
	TFile* infile = TFile::Open(filename,"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::printf("ERROR: Could not find %s. Exiting...\n",filename);
		delete infile;
		return;
	}
	std::printf("\nProcessing data in %s\n",filename);

	int nRings = 24; int nSectors = 32;
	int s_chOffset, r_chOffset;
	std::string s_ADCBranch, s_channelBranch, r_ADCBranch, r_channelBranch;
	if(det=="sd1")
	{
		s_chOffset = 160;
		s_ADCBranch = "det.TSd1sADC";
		s_channelBranch = "det.TSd1sChannel";
		r_chOffset = 128;
		r_ADCBranch = "det.TSd1rADC";
		r_channelBranch = "det.TSd1rChannel";
	}
	else if(det=="sd2")
	{
		s_chOffset = 96;
		s_ADCBranch = "det.TSd2sADC";
		s_channelBranch = "det.TSd2sChannel";
		r_chOffset = 64;
		r_ADCBranch = "det.TSd2rADC";
		r_channelBranch = "det.TSd2rChannel";
	}
	else
	{
		std::printf("ERROR: Unknown detector type. Exiting...\n");
		return;
	}

	//storage variables
	std::string junk;
	int gchan;
	double ped;
	std::vector<double> r_pedestals(nRings), s_pedestals(nSectors);

	//format ring pedestal filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/pedestals_%sr_tree012564.txt", det.data());
	std::printf("Reading pedestals from %s\n",filename);
	//open file
	std::ifstream r_input(filename);
	if(!r_input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(r_input,junk);
	//read & store pedestals
	while(r_input>>gchan)
	{
		r_input>>ped;
		r_pedestals[gchan-r_chOffset] = ped;
	}
	r_input.close();

	//format sector pedestal filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/pedestals_%ss_tree012564.txt", det.data());
	std::printf("Reading pedestals from %s\n",filename);
	//open file
	std::ifstream s_input(filename);
	if(!s_input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(s_input,junk);
	//read & store pedestals
	while(s_input>>gchan)
	{
		s_input>>ped;
		s_pedestals[gchan-s_chOffset] = ped;
	}
	s_input.close();

	//format log output filename (one file for rings & sectors)
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/log_calib_%s_gain%d_tree%06d.root", det.data(),gain,runNumber);
	std::printf("Writing histograms to %s\n",filename);
	//create output file
	TFile* logfile = TFile::Open(filename,"RECREATE");

	//format calibration output filename (separate files for rings & sectors)
	n = std::sprintf(r_txtname, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%sr_gain%d_tree%06d.txt", det.data(),gain,runNumber);
	std::printf("Writing ring gains to %s\n",r_txtname);
	n = std::sprintf(s_txtname, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%ss_gain%d_tree%06d.txt", det.data(),gain,runNumber);
	std::printf("Writing sector gains to %s\n",s_txtname);

	//some variables
	std::vector<double> alphaEnergy = {5.1549,5.48556,5.80477}; // MeV, alpha peaks
	double nbins = 4096; double minx = 0; double maxx = 4096; // specs for 1D plots
	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> r_histMap; //ring histograms
	std::unordered_map<std::string, TH1*> s_histMap; //sector histograms
	//for analysis
	nucleus alpha;
	geometry geo;
	TSpectrum tspec;
	double distance, radius, theta;
	double thickness, E, dE;
	std::vector<double> tempVec;
	std::vector<std::vector<double>> measuredEnergy; // {alpha1, alpha2, alpha3, ...} for each ring
	std::vector<double> avgMeasuredE; // expected energy for each sector
	std::vector<std::array<double,2>> r_outParams, s_outParams; // [pedestal, gain] for each ring/sector

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<int> r_rawADC(*reader, r_ADCBranch.data());
	TTreeReaderArray<int> r_localChannel(*reader, r_channelBranch.data());
	TTreeReaderArray<int> s_rawADC(*reader, s_ADCBranch.data());
	TTreeReaderArray<int> s_localChannel(*reader, s_channelBranch.data());

	std::printf("\nGenerating raw histograms...\n");
	
	//loop over all entries
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		//one histogram for each ring
		for(size_t i=0; i<r_rawADC.GetSize(); i++)
		{
			//force leading zero in name
			n = sprintf(r_chNum,"%02d",r_localChannel[i]);
			name = "channel_r";
			name += r_chNum;
			MyFill(r_histMap,name,";raw ADC channel",nbins,minx,maxx,r_rawADC[i]);

			//one histogram for each sector (ring0 coincidences only)
			//if(r_localChannel[i]==0)
			//{
			//	for(size_t i=0; i<s_rawADC.GetSize(); i++)
			//	{
			//		//force leading zero in name
			//		n = sprintf(s_chNum,"%02d",s_localChannel[i]);
			//		name = "channel_s"; //TODO: change title if I keep this ring0 condition
			//		name += s_chNum;
			//		MyFill(s_histMap,name,";raw ADC channel",nbins,minx,maxx,s_rawADC[i]);
			//	}
			//}
		}
		//one histogram for each sector
		for(size_t i=0; i<s_rawADC.GetSize(); i++)
		{
			//force leading zero in name
			n = sprintf(s_chNum,"%02d",s_localChannel[i]);
			name = "channel_s";
			name += s_chNum;
			MyFill(s_histMap,name,";raw ADC channel",nbins,minx,maxx,s_rawADC[i]);
		}
	}

	std::printf("\nCalculating expected alpha energies...\n");
	
	//use newIris geometry file for positions
	geo.ReadGeometry(geoFile);
	//exit if geometry file not found
	if(geo.Sd1Distance==0 && geo.Sd2Distance==0)
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",geoFile.data());
		return;
	}
	//also print source position
	std::printf("\nSOURCE POSITION = %f\n",sourceZ);
	if(det=="sd1")
	{
		distance = geo.Sd1Distance - sourceZ; // mm
		thickness = geo.Sd1Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}
	else if(det=="sd2")
	{
		distance = geo.Sd2Distance - sourceZ; // mm
		thickness = geo.Sd2Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}

	//generate catima dedx files
	alpha.getInfo("/home/keilah/keilah/newIris/",2,2);
	alpha.Print();
	alpha.EL.makeCatimaTables(alpha.A,alpha.Z,geo.MFoil,geo.MTgt,alpha.mass);
	if(debugFlag)std::printf("alphas = {%.3f, %.3f, %.3f MeV}\n",alphaEnergy[0],alphaEnergy[1],alphaEnergy[2]);
	
	//calculate eloss for each ring
	avgMeasuredE.resize(alphaEnergy.size()); //TODO: confirm all entries initialized as 0?
	for(int i=0; i<nRings; i++)
	{
		//start with radius at center of each ring
		radius = geo.SdInnerRadius+(i+0.5)*(geo.SdOuterRadius-geo.SdInnerRadius)/nRings;
		//then calculate angle (radians)
		theta = std::atan(radius/distance);
		if(debugFlag)std::printf("Ring %d: radius = %.2f mm, distance = %.2f mm, theta = %.2f deg\n",i,radius,distance,theta*TMath::RadToDeg());
		//clear temporary storage
		tempVec.clear();
		for(int j=0; j<alphaEnergy.size(); j++)//loop over alpha peaks
		{
			//reset energies
			dE = 0.;
			E = alphaEnergy[j];

			//use eloss function from S3Hit.cxx
			E -= eloss(alpha, 13. / 27., E, 0.1 * 2.702 * 1.5 / std::cos(theta), IrisMaterial::Al);  // first metal
			E -= eloss(alpha, 30. / 60., E, 0.1 * 2.32 * 3.5 / std::cos(theta), IrisMaterial::SiO2); // SiO2
			E -= eloss(alpha, 13. / 27., E, 0.1 * 2.702 * 0.3 / std::cos(theta), IrisMaterial::Al);  // second metal
			E -= eloss(alpha, 5. / 10., E, 0.1 * 2.3502 * 0.5 / std::cos(theta), IrisMaterial::B);	  // boron junction implant
			dE = eloss(alpha, 14. / 28., E, thickness / std::cos(theta), IrisMaterial::Si);
			if(debugFlag)std::printf("E in Si = %.3f MeV\n",dE);

			//store this dE
			tempVec.push_back(dE);
			//calculate average alpha peak energies
			avgMeasuredE[j]+= (dE/nRings);
		}
		//store all 3 dE's
		measuredEnergy.push_back(tempVec);
		if(debugFlag)std::printf("alpha energies: %.2f, %.2f, %.2f MeV\n",measuredEnergy[i][0],measuredEnergy[i][1],measuredEnergy[i][2]);
	}

	std::printf("\nFinding & fitting peaks...\n");
	r_outParams.resize(nRings);
	s_outParams.resize(nSectors);
	//create part directory
	logfile->cd();
	TDirectory *partDir = logfile->mkdir("rings");
	
	//analyze each ring histogram
	for(auto& iter : r_histMap)
	{
		//get histogram name
		auto title = iter.first;
		int rchan = std::stoi(title.substr(9,2));
		//get histogram
		auto histo = iter.second;

		//create channel subdirectory
		partDir->cd();
		TDirectory *chanDir = partDir->mkdir(title.data());

		//find peaks
		histo->GetXaxis()->SetRangeUser(xlow,xhigh);
		tspec.Search(histo,sigma);
		if(tspec.GetNPeaks() == 3)
		{
			//store peak positions
			double* peaks = tspec.GetPositionX();
			//fit function: gaus
			TF1 g0("g0","gaus"); //peak 1
			TF1 g1("g1","gaus"); //peak 2
			TF1 g2("g2","gaus"); //peak 3
			//fit histogram in select ranges
			histo->Fit(&g0,"Q+","",peaks[0]-width,peaks[0]+width);
			histo->Fit(&g1,"Q+","",peaks[1]-width,peaks[1]+width);
			histo->Fit(&g2,"Q+","",peaks[2]-width,peaks[2]+width);
			std::printf("Resuls for %s:\n",title.data());
			std::printf("peak 1 search %f --> %f fit\n",peaks[0],g0.GetParameter(1));
			std::printf("peak 2 search %f --> %f fit\n",peaks[1],g1.GetParameter(1));
			std::printf("peak 3 search %f --> %f fit \n\n",peaks[2],g2.GetParameter(1));
			//store fit parameter (mean)
			double fits[3] = {g0.GetParameter(1),g1.GetParameter(1),g2.GetParameter(1)};
			//TODO: get error from peak sigma? height?
			//sort lowest to highest X position
			std::vector<int> index(3);
			TMath::Sort(3,peaks,index.data(),false); //false = increasing order
			//make a graph: x = MeV, y = ADC
			TGraph graph;
			//graph.SetPoint(0,0,pedestals[rchan]); //DELETE: for debug only!!!
			for(int i=0; i<3; i++)
			{
				graph.SetPoint(i,measuredEnergy[rchan][i],fits[index[i]]);
				//graph.SetPoint(i+1,measuredEnergy[rchan][i],peaks[index[i]]); //DELETE: for debug only!!!
			}
			//fit function: slope = 1/gain
			TF1 linFit("linFit","[0]*x+[1]");
			linFit.FixParameter(1,r_pedestals[rchan]);
			//do fit
			graph.Fit(&linFit,"Q");
			//store fit parameters
			r_outParams[rchan][0] = 1./linFit.GetParameter(0);
			r_outParams[rchan][1] = linFit.GetParameter(1);
			//write TGraph fit
			chanDir->cd();
			graph.SetMarkerStyle(20);
			graph.Write("calibrationFit");
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks instead of 3 for %s\n",tspec.GetNPeaks(),title.data());
			r_outParams[rchan][0] = 0.;
			r_outParams[rchan][1] = 0.;
		}

		//write raw histogram
		chanDir->cd();
		histo->Write("foundPeaks");
	}

	//write ring parameters to txt file
	std::ofstream r_txtout(r_txtname);
	r_txtout << "ch\tpedestal\tgain"<<std::endl;
	for(int i=0; i<r_outParams.size(); i++)
	{
		r_txtout << i+r_chOffset << "\t" << r_outParams[i][1] << "\t" << r_outParams[i][0] << std::endl;
	}
	r_txtout.close();

	std::printf("Rings done.\n");

	//create part directory
	logfile->cd();
	partDir = logfile->mkdir("sectors");
	//analyze each sector histogram
	for(auto& iter : s_histMap)
	{
		//get histogram name
		auto title = iter.first;
		int schan = std::stoi(title.substr(9,2));
		//get histogram
		auto histo = iter.second;

		//create channel subdirectory
		partDir->cd();
		TDirectory *chanDir = partDir->mkdir(title.data());

		//find peaks
		histo->GetXaxis()->SetRangeUser(xlow,xhigh);
		tspec.Search(histo,sigma,"",0.25);
		if(tspec.GetNPeaks() == 3)
		{
			//store peak positions
			double* peaks = tspec.GetPositionX();
			//fit function: gaus
			TF1 g0("g0","gaus"); //peak 1
			TF1 g1("g1","gaus"); //peak 2
			TF1 g2("g2","gaus"); //peak 3
			//fit histogram in select ranges
			histo->Fit(&g0,"Q+","",peaks[0]-width,peaks[0]+width);
			histo->Fit(&g1,"Q+","",peaks[1]-width,peaks[1]+width);
			histo->Fit(&g2,"Q+","",peaks[2]-width,peaks[2]+width);
			std::printf("Resuls for %s:\n",title.data());
			std::printf("peak 1 search %f --> %f fit\n",peaks[0],g0.GetParameter(1));
			std::printf("peak 2 search %f --> %f fit\n",peaks[1],g1.GetParameter(1));
			std::printf("peak 3 search %f --> %f fit \n\n",peaks[2],g2.GetParameter(1));
			//store fit parameter (mean)
			double fits[3] = {g0.GetParameter(1),g1.GetParameter(1),g2.GetParameter(1)};
			//TODO: get error from peak sigma? height?
			//sort lowest to highest X position
			std::vector<int> index(3);
			TMath::Sort(3,peaks,index.data(),false); //false = increasing order
			//make a graph: x = MeV, y = ADC
			TGraph graph;
			//graph.SetPoint(0,0,pedestals[rchan]); //DELETE: for debug only!!!
			for(int i=0; i<3; i++)
			{
				graph.SetPoint(i,avgMeasuredE[i],fits[index[i]]);
				//graph.SetPoint(i,avgMeasuredE[i],peaks[index[i]]);
				//graph.SetPoint(i+1,avgMeasuredE[i],peaks[index[i]]); //DELETE: for debug only!!!
			}
			//fit function: slope = 1/gain
			TF1 linFit("linFit","[0]*x+[1]");
			linFit.FixParameter(1,s_pedestals[schan]);
			//do fit
			graph.Fit(&linFit,"Q");
			//store fit parameters
			s_outParams[schan][0] = 1./linFit.GetParameter(0);
			s_outParams[schan][1] = linFit.GetParameter(1);
			//write TGraph fit
			chanDir->cd();
			graph.SetMarkerStyle(20);
			graph.Write("calibrationFit");
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks instead of 3 for %s\n",tspec.GetNPeaks(),title.data());
			s_outParams[schan][0] = 0.;
			s_outParams[schan][1] = 0.;
		}

		//write raw histogram
		chanDir->cd();
		histo->Write("foundPeaks");
	}
	
	//write sector parameters to txt file
	std::ofstream s_txtout(s_txtname);
	s_txtout << "ch\tpedestal\tgain"<<std::endl;
	for(int i=0; i<s_outParams.size(); i++)
	{
		s_txtout << i+s_chOffset << "\t" << s_outParams[i][1] << "\t" << s_outParams[i][0] << std::endl;
	}
	s_txtout.close();

	std::printf("Sectors done.\n");

	//close & delete
	logfile->Close();
	infile->Close();
	delete infile;
	delete logfile;

	std::printf("\nFinished CalibrateAlpha()!\n==============================\n");

}

// function for checking alpha calibration with reconstructed energies
void PlotBackAlpha(std::string geoFile, double sourceZ, std::string det, int gain, int runNumber, std::string suffix, double nybins)
{
	bool debugFlag = false;
	std::printf("\nRunning PlotBackAlpha()...\n");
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
		std::printf("ERROR: Could not find %s. Exiting...\n",filename);
		delete infile;
		return;
	}
	std::printf("\nProcessing data in %s\n",filename);

	int chOffset;
	std::string ADCBranch, channelBranch;
	if(det=="sd1s") //TODO: really the rings and sectors should be calibrated together; not independent variables...
	{
		chOffset = 160;
		ADCBranch = "det.TSd1sADC";
		channelBranch = "det.TSd1sChannel";
	}
	else if(det=="sd1r")
	{
		chOffset = 128;
		ADCBranch = "det.TSd1rADC";
		channelBranch = "det.TSd1rChannel";
	}
	else if(det=="sd2s")
	{
		chOffset = 96;
		ADCBranch = "det.TSd2sADC";
		channelBranch = "det.TSd2sChannel";
	}
	else if(det=="sd2r")
	{
		chOffset = 64;
		ADCBranch = "det.TSd2rADC";
		channelBranch = "det.TSd2rChannel";
	}
	else
	{
		std::printf("ERROR: Unknown detector type. Exiting...\n");
		return;
	}

	//some variables
	int nRings = 24; int nSectors = 32;
	std::vector<double> alphaEnergy = {5.1549,5.48556,5.80477}; // MeV, alpha peaks
	double nxbins = nRings; double minx = 0; double maxx = nRings; // MeV, specs for 2D plots //TODO: only works for rings
	double miny = 4; double maxy = 6; // MeV, specs for 2D plots
	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	//for analysis
	nucleus alpha;
	geometry geo;
	double distance, radius;
	double thickness, E;
	std::vector<double> thetaVec(nRings);

	//format calibration input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%s_gain%d_tree%06d_%s.txt", det.data(),gain,runNumber,suffix.data());
	std::printf("Reading calibration from %s\n",filename);
	//storage variables
	std::string junk;
	int lchan, gchan;
	double peds, gains;
	std::vector<std::array<double,2>> calParams(nRings); // [pedestal, gain] for each ring
	//open file
	std::ifstream input(filename);
	if(!input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(input,junk);
	//read & store
	while(input>>gchan)
	{
		input>>peds>>gains;
		lchan = gchan-chOffset;
		calParams[lchan][0] = peds;
		calParams[lchan][1] = gains;
	}
	input.close();

	//format histogram output filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/histo_%s_gain%d_tree%06d_%s.root", det.data(),gain,runNumber,suffix.data());
	std::printf("Writing histogram to %s\n",filename);
	//create output file
	TFile* outfile = TFile::Open(filename,"RECREATE");

	std::printf("\nSetting up energy loss calculations...\n");
	
	//use newIris geometry file for positions
	geo.ReadGeometry(geoFile);
	//exit if geometry file not found
	if(geo.Sd1Distance==0 && geo.Sd2Distance==0)
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",geoFile.data());
		return;
	}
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
	//calculate theta at center of each ring
	for(int i=0; i<nRings; i++)
	{
		radius = geo.SdInnerRadius+(i+0.5)*(geo.SdOuterRadius-geo.SdInnerRadius)/nRings;
		thetaVec[i] = std::atan(radius/distance);
		if(debugFlag)std::printf("Ring %d: radius = %.2f mm, distance = %.2f mm, theta = %.2f deg\n",i,radius,distance,thetaVec[i]*TMath::RadToDeg());
	}

	//generate catima dedx files
	alpha.getInfo("/home/keilah/keilah/newIris/",2,2);
	alpha.Print();
	alpha.EL.makeCatimaTables(alpha.A,alpha.Z,geo.MFoil,geo.MTgt,alpha.mass);

	std::printf("\nReconstructing alpha energies...\n");

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<int> rawADC(*reader, ADCBranch.data());
	TTreeReaderArray<int> localChannel(*reader, channelBranch.data());
	
	//loop over all entries
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		for(size_t i=0; i<rawADC.GetSize(); i++)
		{
			lchan = localChannel[i];
			//apply calibration
			double calE = (rawADC[i]-calParams[lchan][0])*calParams[lchan][1];
			//reconstruct energy
			E = calE; // Si
			E += elossFi(alpha, E, 0.1 * 2.3502 * 0.5 / std::cos(thetaVec[lchan]), IrisMaterial::B);	  // boron junction implant
			E += elossFi(alpha, E, 0.1 * 2.702 * 0.3 / std::cos(thetaVec[lchan]), IrisMaterial::Al);  // second metal
			E += elossFi(alpha, E, 0.1 * 2.32 * 3.5 / std::cos(thetaVec[lchan]), IrisMaterial::SiO2); // SiO2
			E += elossFi(alpha, E, 0.1 * 2.702 * 1.5 / std::cos(thetaVec[lchan]), IrisMaterial::Al);  // first metal
			//fill histogram
			name = "h";
			MyFill(histMap,name,"Reconstructed Alpha Energies;Channel;Energy (MeV)",nxbins,minx,maxx,nybins,miny,maxy,lchan,E);
		}
	}

	std::printf("\nWriting histograms...\n");

	//write histograms
	outfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	//close & delete
	outfile->Close();
	infile->Close();
	delete infile;
	delete outfile;

	std::printf("\nFinished PlotBackAlpha()!\n==============================\n");

}

// function for (Ag,Ag) no target elastic scattering calibration
void CalibrateAg(std::string geoFile, std::string det, int gain, int runNumber, double xlow=1500, double xhigh=2000)
{
	bool debugFlag = false;
	std::printf("\nRunning CalibrateAg()...\n");
	std::printf("DETECTOR: %s\nGAIN: %i\nRUN: %i\n",det.data(),gain,runNumber);

	//variables for sprintf
	int n;
	char filename[100],r_txtname[100],s_txtname[100];
	char r_chNum[10],s_chNum[10];
	//format input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/WorkingData/uncalibrated/tree%06d.root", runNumber);	
	//open file
	TFile* infile = TFile::Open(filename,"READ");
	if(infile == nullptr || !infile->IsOpen())
	{
		std::printf("ERROR: Could not find %s. Exiting...\n",filename);
		delete infile;
		return;
	}
	std::printf("\nProcessing data in %s\n",filename);

	int nRings = 24; int nSectors = 32;
	int s_chOffset, r_chOffset;
	std::string s_mulBranch, s_ADCBranch, s_energyBranch, s_channelBranch, r_mulBranch, r_energyBranch, r_ADCBranch, r_channelBranch;
	if(det=="sd1" || det=="sd1r" || det=="sd1s")
	{
		s_chOffset = 160;
		s_mulBranch = "det.TSd1sMul";
		s_ADCBranch = "det.TSd1sADC";
		s_energyBranch = "det.TSd1sEnergy";
		s_channelBranch = "det.TSd1sChannel";
		r_chOffset = 128;
		r_mulBranch = "det.TSd1rMul";
		r_ADCBranch = "det.TSd1rADC";
		r_energyBranch = "det.TSd1rEnergy";
		r_channelBranch = "det.TSd1rChannel";
	}
	else if(det=="sd2" || det=="sd2r" || det=="sd2s")
	{
		s_chOffset = 96;
		s_mulBranch = "det.TSd2sMul";
		s_ADCBranch = "det.TSd2sADC";
		s_energyBranch = "det.TSd2sEnergy";
		s_channelBranch = "det.TSd2sChannel";
		r_chOffset = 64;
		r_mulBranch = "det.TSd2rMul";
		r_ADCBranch = "det.TSd2rADC";
		r_energyBranch = "det.TSd2rEnergy";
		r_channelBranch = "det.TSd2rChannel";
	}
	else
	{
		std::printf("ERROR: Unknown detector type. Exiting...\n");
		return;
	}

	//storage variables
	std::string junk;
	int gchan;
	double ped;
	std::vector<double> r_pedestals(nRings), s_pedestals(nSectors);

	//format ring pedestal filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/pedestals_%sr_tree012564.txt", det.data());
	std::printf("Reading pedestals from %s\n",filename);
	//open file
	std::ifstream r_input(filename);
	if(!r_input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(r_input,junk);
	//read & store pedestals
	while(r_input>>gchan)
	{
		r_input>>ped;
		r_pedestals[gchan-r_chOffset] = ped;
	}
	r_input.close();

	//format sector pedestal filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/pedestals_%ss_tree012564.txt", det.data());
	std::printf("Reading pedestals from %s\n",filename);
	//open file
	std::ifstream s_input(filename);
	if(!s_input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(s_input,junk);
	//read & store pedestals
	while(s_input>>gchan)
	{
		s_input>>ped;
		s_pedestals[gchan-s_chOffset] = ped;
	}
	s_input.close();

	//simulation file
	std::string sim_filename = "/home/keilah/keilah/S2385_41K/Simulation/sim_41K_AgAg_notarget.root";
	std::printf("Reading simulation from %s\n",sim_filename.data());
	//open file
	TFile* simfile = TFile::Open(sim_filename.c_str(),"READ");
	if(simfile == nullptr || !simfile->IsOpen())
	{
		std::printf("ERROR: Could not find %s. Exiting...\n",sim_filename.data());
		infile->Close();
		delete infile;
		delete simfile;
		return;
	}

	//format log output filename (one file for rings & sectors)
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/log_calib_%s_gain%d_tree%06d.root", det.data(),gain,runNumber);
	std::printf("Writing histograms to %s\n",filename);
	//create output file
	TFile* logfile = TFile::Open(filename,"RECREATE");

	//format calibration output filename (separate files for rings & sectors)
	n = std::sprintf(r_txtname, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%sr_gain%d_tree%06d.txt", det.data(),gain,runNumber);
	std::printf("Writing ring gains to %s\n",r_txtname);
	n = std::sprintf(s_txtname, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%ss_gain%d_tree%06d.txt", det.data(),gain,runNumber);
	std::printf("Writing sector gains to %s\n",s_txtname);

	//some variables
	double nbins = 512; double minx = 0; double maxx = 4096; // specs for 1D plots
	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> r_histMap, r_simHistMap; //ring histograms
	std::unordered_map<std::string, TH1*> s_histMap, s_simHistMap; //sector histograms
	//for analysis
	nucleus alpha;
	geometry geo;
	TSpectrum tspec;
	double distance, radius, theta;
	double thickness, E, dE;
	std::vector<double> r_expectedEnergy, s_expectedEnergy;
	std::vector<std::array<double,2>> r_outParams, s_outParams; // [pedestal, gain] for each ring/sector

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<double> ICADC(*reader, "det.TICADC");
	TTreeReaderValue<int> r_Mul(*reader, r_mulBranch.data());
	TTreeReaderArray<int> r_rawADC(*reader, r_ADCBranch.data());
	TTreeReaderArray<int> r_localChannel(*reader, r_channelBranch.data());
	TTreeReaderValue<int> s_Mul(*reader, s_mulBranch.data());
	TTreeReaderArray<int> s_rawADC(*reader, s_ADCBranch.data());
	TTreeReaderArray<int> s_localChannel(*reader, s_channelBranch.data());

	std::printf("\nGenerating raw histograms...\n");
	
	//loop over all entries
	double nloop = 0;
	auto nevents = reader->GetEntries();
	while(reader->Next())
	{
		if(ICADC.GetSize()>0 && ICADC[0]>1340 && ICADC[0]<1700) //IC gates (data)
		{
			if(*r_Mul==1) //ring gates (data)
			{
				//force leading zero in name
				n = sprintf(r_chNum,"%02d",r_localChannel[0]);
				name = "channel_r";
				name += r_chNum;
				MyFill(r_histMap,name,";raw ADC channel",nbins,minx,maxx,r_rawADC[0]);

				if(*s_Mul==1 && r_localChannel[0]==0) //sector gates (data)
				{
					//force leading zero in name
					n = sprintf(s_chNum,"%02d",s_localChannel[0]);
					name = "channel_s";
					name += s_chNum;
					MyFill(s_histMap,name,";raw ADC channel",nbins,minx,maxx,s_rawADC[0]);
				}
			}
		}
	}

	std::printf("\nCalculating expected elastic scattering energies...\n");

	//initialize TTreeReader
	TTreeReader* simreader = new TTreeReader("Iris",simfile);
	TTreeReaderValue<int> r_simMul(*simreader, r_mulBranch.data());
	TTreeReaderArray<double> r_simEnergy(*simreader, r_energyBranch.data());
	TTreeReaderArray<int> r_simChannel(*simreader, r_channelBranch.data());
	TTreeReaderValue<int> s_simMul(*simreader, s_mulBranch.data());
	TTreeReaderArray<double> s_simEnergy(*simreader, s_energyBranch.data());
	TTreeReaderArray<int> s_simChannel(*simreader, s_channelBranch.data());
	
	//loop over all entries
	nloop = 0;
	nevents = simreader->GetEntries();
	while(simreader->Next())
	{
		if(*r_simMul==1) //ring gates (simulation)
		{
			if(r_simChannel[0]==-1){continue;} //skip ring -1 (default) from simulation
			//force leading zero in name
			n = sprintf(r_chNum,"%02d",r_simChannel[0]);
			name = "sim_r";
			name += r_chNum;
			MyFill(r_simHistMap,name,";simulated energy (MeV)",125,0,250,r_simEnergy[0]); //MeV

			if(*s_simMul==1 && r_simChannel[0]==0) //sector gates (simulation)
			{
				//force leading zero in name
				n = sprintf(s_chNum,"%02d",s_simChannel[0]);
				name = "sim_s";
				name += s_chNum;
				MyFill(s_simHistMap,name,";simulated energy (MeV)",125,0,250,s_simEnergy[0]); //MeV
			}
		}
	}

	r_expectedEnergy.resize(nRings);
	s_expectedEnergy.resize(nSectors);
	//create sim directory
	logfile->cd();
	TDirectory *simDir = logfile->mkdir("simulation");
	//analyze each simulated ring histogram
	for(auto& iter : r_simHistMap)
	{
		//get histogram name
		auto title = iter.first;
		int rchan = std::stoi(title.substr(5,2));
		//get histogram
		auto histo = iter.second;

		//create channel subdirectory
		simDir->cd();
		TDirectory *chanDir = simDir->mkdir(title.data());

		//find sim peaks
		histo->GetXaxis()->SetRangeUser(170,230); //MeV
		tspec.Search(histo);
		if(tspec.GetNPeaks() == 1)
		{
			//store sim peak positions
			double* peaks = tspec.GetPositionX();
			//fit function: gaus
			TF1 g0("g0","gaus");
			//fit sim histogram in select range
			histo->Fit(&g0,"Q+","",peaks[0]-25,peaks[0]+25);
			if(debugFlag)std::printf("Resuls for %s:\n",title.data());
			if(debugFlag)std::printf("peak search %f --> %f fit\n",peaks[0],g0.GetParameter(1));
			//TODO: get error from peak sigma? height?
			//save expected energy (MeV)
			r_expectedEnergy[rchan] = g0.GetParameter(1);
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks instead of 1 for %s\n",tspec.GetNPeaks(),title.data());
			r_expectedEnergy[rchan] = 0.;
		}

		//write sim histogram
		chanDir->cd();
		histo->Write("foundPeaks");
	}

	std::printf("\nFinding & fitting peaks...\n");

	r_outParams.resize(nRings);
	s_outParams.resize(nSectors);
	//create part directory
	logfile->cd();
	TDirectory *partDir = logfile->mkdir("rings");
	
	//analyze each ring histogram
	for(auto& iter : r_histMap)
	{
		//get histogram name
		auto title = iter.first;
		int rchan = std::stoi(title.substr(9,2));
		//get histogram
		auto histo = iter.second;

		//create channel subdirectory
		partDir->cd();
		TDirectory *chanDir = partDir->mkdir(title.data());

		//find peaks
		histo->GetXaxis()->SetRangeUser(xlow,xhigh);
		tspec.Search(histo,3);
		if(tspec.GetNPeaks() > 0)
		{
			//store peak positions (automatically sorted by height)
			double* peaks = tspec.GetPositionX();
			//fit function: gaus
			TF1 g0("g0","gaus");
			//fit tallest peak in select range
			histo->Fit(&g0,"Q+","",peaks[0]-100,peaks[0]+100);
			if(debugFlag)std::printf("Resuls for %s:\n",title.data());
			if(debugFlag)std::printf("peak 1 search %f --> %f fit\n",peaks[0],g0.GetParameter(1));
			//TODO: get error from peak sigma? height?
			//make a graph: x = MeV, y = ADC
			TGraph graph;
			graph.SetPoint(0,0,r_pedestals[rchan]);
			graph.SetPoint(1,r_expectedEnergy[rchan],peaks[0]);
			//fit function: slope = 1/gain
			TF1 linFit("linFit","[0]*x+[1]");
			linFit.FixParameter(1,r_pedestals[rchan]);
			//do fit
			graph.Fit(&linFit,"Q");
			//store fit parameters
			r_outParams[rchan][0] = 1./linFit.GetParameter(0);
			r_outParams[rchan][1] = linFit.GetParameter(1);
			//write TGraph fit
			chanDir->cd();
			graph.SetMarkerStyle(20);
			graph.Write("calibrationFit");
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks for %s\n",tspec.GetNPeaks(),title.data());
			r_outParams[rchan][0] = 0.;
			r_outParams[rchan][1] = 0.;
		}

		//write raw histogram
		chanDir->cd();
		histo->Write("foundPeaks");
	}

	//write ring parameters to txt file
	std::ofstream r_txtout(r_txtname);
	r_txtout << "ch\tpedestal\tgain"<<std::endl;
	for(int i=0; i<r_outParams.size(); i++)
	{
		r_txtout << i+r_chOffset << "\t" << r_outParams[i][1] << "\t" << r_outParams[i][0] << std::endl;
	}
	r_txtout.close();

	std::printf("Rings done.\n");

	//create part directory
	logfile->cd();
	partDir = logfile->mkdir("sectors");
	//analyze each sector histogram
	for(auto& iter : s_histMap)
	{
		//get histogram name
		auto title = iter.first;
		int schan = std::stoi(title.substr(9,2));
		//get histogram
		auto histo = iter.second;

		//create channel subdirectory
		partDir->cd();
		TDirectory *chanDir = partDir->mkdir(title.data());

		//find peaks
		histo->GetXaxis()->SetRangeUser(xlow,xhigh);
		tspec.Search(histo,3);
		if(tspec.GetNPeaks() > 0)
		{
			//store peak positions (automatically sorted by height)
			double* peaks = tspec.GetPositionX();
			//fit function: gaus
			TF1 g0("g0","gaus");
			//fit tallest peak in select range
			histo->Fit(&g0,"Q+","",peaks[0]-100,peaks[0]+100);
			if(debugFlag)std::printf("Resuls for %s:\n",title.data());
			if(debugFlag)std::printf("peak 1 search %f --> %f fit\n",peaks[0],g0.GetParameter(1));
			//TODO: get error from peak sigma? height?
			//make a graph: x = MeV, y = ADC
			TGraph graph;
			graph.SetPoint(0,0,s_pedestals[schan]);
			graph.SetPoint(1,r_expectedEnergy[0],peaks[0]); //ring0 energy
			//fit function: slope = 1/gain
			TF1 linFit("linFit","[0]*x+[1]");
			linFit.FixParameter(1,s_pedestals[schan]);
			//do fit
			graph.Fit(&linFit,"Q");
			//store fit parameters
			s_outParams[schan][0] = 1./linFit.GetParameter(0);
			s_outParams[schan][1] = linFit.GetParameter(1);
			//write TGraph fit
			chanDir->cd();
			graph.SetMarkerStyle(20);
			graph.Write("calibrationFit");
		}
		else
		{
			std::printf("WARNING: TSpectrum found %i peaks for %s\n",tspec.GetNPeaks(),title.data());
			s_outParams[schan][0] = 0.;
			s_outParams[schan][1] = 0.;
		}

		//write raw histogram
		chanDir->cd();
		histo->Write("foundPeaks");
	}
	
	//write sector parameters to txt file
	std::ofstream s_txtout(s_txtname);
	s_txtout << "ch\tpedestal\tgain"<<std::endl;
	for(int i=0; i<s_outParams.size(); i++)
	{
		s_txtout << i+s_chOffset << "\t" << s_outParams[i][1] << "\t" << s_outParams[i][0] << std::endl;
	}
	s_txtout.close();

	std::printf("Sectors done.\n");

	//close & delete
	logfile->Close();
	simfile->Close();
	infile->Close();
	delete infile;
	delete simfile;
	delete logfile;

	std::printf("\nFinished CalibrateAg()!\n");
}

// function for checking (Ag,Ag) calibration with reconstructed beam energy
void PlotBackBeam(std::string geoFile, std::string det, int gain, int runNumber, std::string suffix, int nybins=100, double miny=0, double maxy=100)
{
	bool debugFlag = true;
	std::printf("\nRunning PlotBackBeam()...\n");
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
		std::printf("ERROR: Could not find %s. Exiting...\n",filename);
		delete infile;
		return;
	}
	std::printf("\nProcessing data in %s\n",filename);

	int chOffset;
	std::string ADCBranch, channelBranch;
	if(det=="sd1s") //TODO: combine the rings and sectors?
	{
		chOffset = 160;
		ADCBranch = "det.TSd1sADC";
		channelBranch = "det.TSd1sChannel";
	}
	else if(det=="sd1r")
	{
		chOffset = 128;
		ADCBranch = "det.TSd1rADC";
		channelBranch = "det.TSd1rChannel";
	}
	else if(det=="sd2s")
	{
		chOffset = 96;
		ADCBranch = "det.TSd2sADC";
		channelBranch = "det.TSd2sChannel";
	}
	else if(det=="sd2r")
	{
		chOffset = 64;
		ADCBranch = "det.TSd2rADC";
		channelBranch = "det.TSd2rChannel";
	}
	else
	{
		std::printf("ERROR: Unknown detector type. Exiting...\n");
		return;
	}

	//some variables
	int nRings = 24; int nSectors = 32;
	double nxbins = nRings; double minx = 0; double maxx = nRings; // MeV, specs for 2D plots //TODO: only works for rings
	//for MyFill functions
	std::string name;
	std::unordered_map<std::string, TH1*> histMap;
	//for analysis
	nucleus beam;
	geometry geo;
	double distance, radius;
	double thickness, E;
	std::vector<double> thetaVec(nRings);

	//format calibration input filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/calib_%s_gain%d_tree%06d_%s.txt", det.data(),gain,runNumber,suffix.data());
	std::printf("Reading calibration from %s\n",filename);
	//storage variables
	std::string junk;
	int lchan, gchan;
	double peds, gains;
	std::vector<std::array<double,2>> calParams(nRings); // [pedestal, gain] for each ring
	//open file
	std::ifstream input(filename);
	if(!input.is_open())
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",filename);
		return;
	}
	//skip header row
	std::getline(input,junk);
	//read & store
	while(input>>gchan)
	{
		input>>peds>>gains;
		lchan = gchan-chOffset;
		calParams[lchan][0] = peds;
		calParams[lchan][1] = gains;
	}
	input.close();

	//format histogram output filename
	n = std::sprintf(filename, "/home/keilah/keilah/S2385_41K/Calibrations/histo_%s_gain%d_tree%06d_%s.root", det.data(),gain,runNumber,suffix.data());
	std::printf("Writing histogram to %s\n",filename);
	//create output file
	TFile* outfile = TFile::Open(filename,"RECREATE");

	std::printf("\nSetting up energy loss calculations...\n");
	
	//use newIris geometry file for positions
	geo.ReadGeometry(geoFile);
	//exit if geometry file not found
	if(geo.Sd1Distance==0 && geo.Sd2Distance==0)
	{
		std::printf("ERROR: Could not open %s. Exiting...\n",geoFile.data());
		return;
	}
	if(det=="sd1s" || det=="sd1r")
	{
		distance = geo.Sd1Distance; // mm
		thickness = geo.Sd1Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}
	else if(det=="sd2s" || det=="sd2r")
	{
		distance = geo.Sd2Distance; // mm
		thickness = geo.Sd2Thickness * 2.3212 * 0.1; // um*g/cm^3*0.1
	}
	//calculate theta at center of each ring
	for(int i=0; i<nRings; i++)
	{
		radius = geo.SdInnerRadius+(i+0.5)*(geo.SdOuterRadius-geo.SdInnerRadius)/nRings;
		thetaVec[i] = std::atan(radius/distance);
		if(debugFlag)std::printf("Ring %d: radius = %.2f mm, distance = %.2f mm, theta = %.2f deg\n",i,radius,distance,thetaVec[i]*TMath::RadToDeg());
	}

	//get IC gas thickness from pressure
	double ICLength = 22.9 * 0.00318 * geo.ICPressure; // cm*mg/cm^3

	//generate catima dedx files
	beam.getInfo("/home/keilah/keilah/newIris/",22,19); // nucleus.getInfo(path,N,Z)
	beam.Print();
	beam.EL.makeCatimaTables(beam.A,beam.Z,geo.MFoil,geo.MTgt,beam.mass);

	std::printf("\nReconstructing beam energies...\n");

	//initialize TTreeReader
	TTreeReader* reader = new TTreeReader("Iris",infile);
	TTreeReaderArray<int> rawADC(*reader, ADCBranch.data());
	TTreeReaderArray<int> localChannel(*reader, channelBranch.data());
	
	//set up progress print statements
	uint64_t nevents = reader->GetEntries();
	std::printf("Total events: %lu\n",nevents);

	double percent = 0.05;
	uint64_t flush_val = nevents * percent;
	uint64_t flush_count = 0;
	uint64_t count = 0;

	//loop over all entries
	while(reader->Next())
	{
		count++;
		if(count == flush_val)
		{
			flush_count++;
			count = 0;
			std::printf("\rPercent of data processed: %.0f%%",flush_count*percent*100);
			std::fflush(stdout);
		}
		for(size_t i=0; i<rawADC.GetSize(); i++)
		{
			lchan = localChannel[i];
			//apply calibration
			double calE = (rawADC[i]-calParams[lchan][0])*calParams[lchan][1];
			//calculate cos(theta)
			double cosTheta = std::cos(thetaVec[lchan]);
			
			//reconstruct energy to just before S3/after target
			E = calE; // Si (measured energy)
			E += elossFi(beam, E, 0.1 * 2.3502 * 0.5 / cosTheta, IrisMaterial::B);	// boron junction implant
			E += elossFi(beam, E, 0.1 * 2.702 * 0.3 / cosTheta, IrisMaterial::Al);  // second metal
			E += elossFi(beam, E, 0.1 * 2.32 * 3.5 / cosTheta, IrisMaterial::SiO2); // SiO2
			E += elossFi(beam, E, 0.1 * 2.702 * 1.5 / cosTheta, IrisMaterial::Al);  // first metal
			name = "h_afterAg";
			MyFill(histMap,name,"Reconstructed Beam Energy: After Foil;Channel;Energy (MeV)",nxbins,minx,maxx,nybins,miny,maxy,lchan,E);
			
			//reconstruct energy to center of Ag foil
			E += elossFi(beam, E, geo.FoilThickness / 2. / cosTheta, IrisMaterial::Foil);	// 2nd half of Ag
			name = "h_halfAg";
			MyFill(histMap,name,"Reconstructed Beam Energy: Center of Foil;Channel;Energy (MeV)",nxbins,minx,maxx,nybins,miny,maxy,lchan,E);
			
			//reconstruct energy to before Ag foil
			E += elossFi(beam, E, geo.FoilThickness / 2., IrisMaterial::Foil);	// 1st half of Ag
			name = "h_beforeAg";
			MyFill(histMap,name,"Reconstructed Beam Energy: Before Foil;Channel;Energy (MeV)",nxbins,minx,maxx,nybins,miny,maxy,lchan,E);
			
			//reconstruct energy to accelerator 
			E += elossFi(beam, E, 0.05 * 3.44 * 0.1, IrisMaterial::Si3N4);	// IC exit window
			E += elossFi(beam, E, ICLength, IrisMaterial::C4H10);	  		// IC gas
			E += elossFi(beam, E, 0.05 * 3.44 * 0.1, IrisMaterial::Si3N4);	// IC entrance window
			name = "h_beforeIC";
			MyFill(histMap,name,"Reconstructed Beam Energy: At Accelerator;Channel;Energy (MeV)",nxbins,minx,maxx,nybins,miny,maxy,lchan,E);
		}
	}

	std::printf("\n\nWriting histograms...\n");

	//write histograms
	outfile->cd();
	for(auto& iter : histMap)
		iter.second->Write();
	//close & delete
	outfile->Close();
	infile->Close();
	delete infile;
	delete outfile;

	std::printf("\nFinished PlotBackBeam()!\n==============================\n");

}

void CalibrateS3()
{
	double sd1sourceZ = 70.; //mm
	double sd2sourceZ = 495.; //mm
	std::string geometryFile = "/home/keilah/keilah/S2385_41K/Configurations/geometry.txt";
	
	/***gain 15 (to check code works)***/
	//CalibrateAlpha(geometryFile,sd1sourceZ,"sd1",15,12566,600,1000);
	//CalibrateAlpha(geometryFile,sd2sourceZ,"sd2",15,12566,200,600);
	//PlotBackAlpha(geometryFile,sd1sourceZ,"sd1r",15,12566,"Nov30",100);
	//PlotBackAlpha(geometryFile,sd2sourceZ,"sd2r",15,12566,"Nov30",100);

	/***gain 6 (closest to real Sd2 data)***/
	//CalibrateAlpha(geometryFile,sd2sourceZ,"sd2",6,11976,0,100,4); //width=4
	//PlotBackAlpha(geometryFile,sd2sourceZ,"sd2r",6,11976,"Dec01",27);

	/***gain 4 (note: Sd1 sectors 0-15 need shaping time correction)***/
	//CalibrateAlpha(geometryFile,sd1sourceZ,"sd1",4,11976,20,120,3,1); //width=3,sigma=1
	//PlotBackAlpha(geometryFile,sd1sourceZ,"sd1r",4,11976,"Dec01",27);

	/***gain 1, no target runs (for sd1)***/
	//CalibrateAg(geometryFile,"sd1",1,12393,1400,3000);
	PlotBackBeam(geometryFile,"sd1r",1,12393,"Dec04",1200,0,300);
}
