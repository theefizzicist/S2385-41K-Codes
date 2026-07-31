'''
scalePulser.py

scales pulser peak data

Keilah Davis
July 2026
'''

import numpy as np

def main():
	'''
	Everything here executes when scalePulser.py is the main program
	'''

	# calibrations directory
	maindir = "/Users/theefizzicist/Documents/Projects/41K-p-a/Calibrations/" #must include last /

	# subdirectory
	subdir = ""
	
	#rarely need to edit anything below this line
	fulldir = maindir+subdir
	ScaleWithPulser(fulldir,12394,12140)#,11980)

def ScaleWithPulser(dirstr,fromrun,torun):#,alpharun):
	'''
	ScaleWithPulser(string dirstr, int fromrun, int torun):

	Scales alpha calibration using pulser data
	Required parameters: main directory, gain A pulser run, gain B pulser run, gain B alpha run
	Optional parameters: none

	'''
	# pulser peak files
	ffrom = dirstr+"pulsers_tree0"+str(fromrun)+".txt"
	fto = dirstr+"pulsers_tree0"+str(torun)+".txt"
	# alpha calibration file
	falpha = dirstr+"calib_Yd_gain12_July30.txt"
	# output file
	fout = dirstr+"calib_Yd_gain10_scaledPulser.txt"

	# open input files
	fromarray = np.loadtxt(ffrom,dtype=float,skiprows=1)
	toarray = np.loadtxt(fto,dtype=float,skiprows=1)
	alphaarray = np.loadtxt(falpha,dtype=float,skiprows=1)

	# array for output
	rows = len(alphaarray[:,0])
	cols = len(alphaarray[0,:])
	outarray = np.zeros((rows,cols))
	#ratioarray[:] = np.nan
	#ratioarray[:] = -1. 

	# save channel numbers
	outarray[:,0] = alphaarray[:,0]
	# save offsets
	outarray[:,1] = alphaarray[:,1]

	# calculation loop
	for i in range(rows):
		# newgain = alphagain * topeak/frompeak
		newgain = alphaarray[i,2] * toarray[i,1]/fromarray[i,1]
		#store in output array
		outarray[i,2] = newgain

	# save to txt file
	headstr = "ch\toffset\tgain"
	np.savetxt(fout,outarray,fmt=['%.0f','%.4f','%.4e'], delimiter='\t',header=headstr)

	print(" -> Finished!")


# execute program
if __name__ == '__main__':
	main()