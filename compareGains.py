'''
compareGains.py

plots & compares gains from calibration methods

Keilah Davis
July 2026
'''

import numpy as np
import matplotlib.pyplot as plt

def main():
	'''
	Everything here executes when compareGains.py is the main program
	'''

	# calibrations directory
	maindir = "/Users/theefizzicist/Documents/Projects/41K-p-a/Calibrations/" #must include last /

	# subdirectory
	subdir = ""

	# baseline gain
	basegain = "calib_Yd_gain10_scaledPulser.txt"
	
	#rarely need to edit anything below this line
	fulldir = maindir+subdir
	PlotRatios(fulldir,basegain,"calib_Yd_gain10_000-064.txt","calib_Yd_gain10_065-110.txt")


def PlotRatios(dirstr,basestr,earlystr,latestr):
	'''
	PlotRatios(string dirstr, string baseline, string early, string late):

	calculates ratio of two calibration parameters to a baseline gain
	Required parameters: main directory, baseline/reference gain, "early" gain, "late" gain
	Optional parameters: none

	'''
	print(" -> Calculating ratios...")

	# open calibration files
	fbase = dirstr+basestr
	fearly = dirstr+earlystr
	flate = dirstr+latestr
	basearray = np.loadtxt(fbase,dtype=float)
	earlyarray = np.loadtxt(fearly,dtype=float,skiprows=1)
	latearray = np.loadtxt(flate,dtype=float,skiprows=1)

	# check which reference rate
	#if("Lee" in oldstr): 
	#	text = "_toLee2009"
	#elif("reaclib" in oldstr): 
	#	text = "_toReaclib"
	#else: 
	#	text = "_toUnknown"

	# array for storing ratios
	rows = len(basearray[:,0])
	cols = 3
	ratioarray = np.zeros((rows,cols)) #TODO: should this be a different value?
	#ratioarray[:] = np.nan
	#ratioarray[:] = -1. 

	# save channel numbers
	ratioarray[:,0] = basearray[:,0]

	# calculation loop
	for i in range(rows):
		if( basearray[i,2]!=0 ):
			if( earlyarray[i,2]!=np.inf and earlyarray[i,2]!=0 ):
				#calculate ratio
				ratio = earlyarray[i,2]/basearray[i,2]
				#store in column 1
				ratioarray[i,1] = ratio
			if( latearray[i,2]!=np.inf and latearray[i,2]!=0 ):
				#calculate ratio
				ratio = latearray[i,2]/basearray[i,2]
				#store in column 2
				ratioarray[i,2] = ratio
		else:
			ratioarray[i,2] = np.nan

	# save to txt file
	foutstr = dirstr+"ratio_toScaledPulserGain.txt"
	headstr = "ch\tearlyRatio\tlateRatio"
	np.savetxt(foutstr,ratioarray,fmt=['%.0f','%.4e','%.4e'], delimiter='\t',header=headstr)
	print("Finished!")

	print(" -> Plotting gains...")

	# plot: recommended & talys ratios
	fig, ax = plt.subplots()
	ax.hlines((1),-1,128,colors='k',linestyles='-')
	my_plot(ax,ratioarray[:,0]-192,ratioarray[:,1],{'marker':'.','linestyle':'None','color':'tab:blue'},'early (000-064)')
	my_plot(ax,ratioarray[:,0]-192,ratioarray[:,2],{'marker':'.','linestyle':'None','color':'tab:orange'},'late (065-110)')
	ax.set_xlabel('Yd Channel')
	ax.set_ylabel('ratio to scaled pulser')
	ax.set_xlim(0,128)
	ax.set_ylim(0.95,1.2)
	#ax.set_yscale('log')
	ax.tick_params(which='both',direction='in')
	ax.legend(loc="lower right")
	fig.savefig(foutstr.replace("txt","pdf"))
	# plot again with zoomed-in axes
	ax.set_ylim(0.99,1.02)
	fig.savefig(foutstr.replace(".txt","-yzoomed.pdf"))
	# plot again with zoomed-in axes
	ax.set_xlim(90,120)
	ax.set_ylim(0.99,1.02)
	fig.savefig(foutstr.replace(".txt","-zoomed.pdf"))

	print("Finished!")


def my_plot(ax, xdata, ydata, param_dict,labeltxt="label"):
	'''
    my_plotter(Axes ax, array xdata, array ydata, param_dict):

    A helper function to make a graph. For more info, see https://matplotlib.org/stable/users/explain/quick_start.html#making-a-helper-functions
    '''
	out = ax.plot(xdata, ydata, **param_dict, label=labeltxt)
	return out

def my_errorplot(ax, xdata, ydata, yerr, param_dict, labeltxt="label"):
	'''
    my_plotter(Axes ax, array xdata, array ydata, param_dict):

    A helper function to make a graph. For more info, see https://matplotlib.org/stable/users/explain/quick_start.html#making-a-helper-functions
    '''
	out = ax.errorbar(xdata, ydata, yerr, **param_dict, label=labeltxt)
	return out

# execute program
if __name__ == '__main__':
	main()