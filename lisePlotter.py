'''
lisePlotter.py

plotting LISE++ kinematics text files for IRIS

Keilah Davis
April 2026
keilahdavis@fastmail.com
'''


import numpy as np
import matplotlib.pyplot as plt
#import matplotlib.ticker as ticker

def main():
	'''
	Everything here executes when lisePlotter.py is the main program
	'''

	# mass numbers
	mass_tlP = 1		# 4He, 1H
	mass_blP = 41		# 38Ar, 41K
	# txt file tag
	rxn = "pp"		# options: pa, pp (reaction channel)
	level = "_gs"	# options: _gs, _3.937, _6.276, _8.391 (blP excited state)
	thickness = "_50um"	# options: _50um (target thickness)
	# input & output directory
	fulldir = "/Users/theefizzicist/Documents/Projects/41K-p-a/LISE/" #must include last /
	
	PlotKin(fulldir,rxntag=rxn,thicktag=thickness,lvltag=level,mblP=mass_blP,mtlP=mass_tlP)

def PlotKin(dirstr,rxntag,thicktag,lvltag,mblP,mtlP):
	'''
	PlotKin(string dirstr, string thetafile, string energyfile)
	'''
	# LISE txt files
	thetafile = "lise_41K_"+rxntag+"_theta-vs-theta"+thicktag+lvltag+".txt"	# theta vs. theta
	energyfile = "lise_41K_"+rxntag+"_energy-vs-theta"+thicktag+lvltag+".txt"	# energy vs. theta
	# open input files
	array_theta = np.loadtxt(dirstr+thetafile,dtype=float,skiprows=5) # columns: tlP theta (lab deg), blP theta (lab deg)
	array_energy = np.loadtxt(dirstr+energyfile,dtype=float,skiprows=5) # columns: tlP theta (lab deg), tlP energy (MeV/u), blP theta (lab deg), blP energy (MeV/u)

	# plot: blP theta vs. tlP theta
	fig, ax = plt.subplots()
	my_plot(ax,array_theta[:,0],array_theta[:,1],{'linestyle':'-','color':'#A82F30'})
	ax.set_xlabel(r'$\theta_{tlP}$ (lab, deg)',fontsize=12)
	ax.set_ylabel(r'$\theta_{blP}$ (lab, deg)',fontsize=12)
	ax.tick_params(direction='in',top=True,right=True) #adds tick marks to top & right
	fig.savefig(dirstr+"plot-theta-E_41K_"+rxntag+thicktag+lvltag+".pdf")
	fig.savefig(dirstr+"plot-theta-E_41K_"+rxntag+thicktag+lvltag+".png")

	# plot: blP E vs. theta
	fig, ax = plt.subplots()
	my_plot(ax,array_energy[:,2],array_energy[:,3]*mblP,{'linestyle':'-','color':'#A82F30'})
	ax.set_xlabel(r'$\theta_{blP}$ (lab, deg)',fontsize=12)
	ax.set_ylabel('Energy (MeV)',fontsize=12)
	ax.tick_params(direction='in',top=True,right=True) #adds tick marks to top & right
	#ax.legend(loc="upper right",fontsize=12)
	fig.savefig(dirstr+"plot-E-theta-blP_41K_"+rxntag+thicktag+lvltag+".pdf")
	fig.savefig(dirstr+"plot-E-theta-blP_41K_"+rxntag+thicktag+lvltag+".png")

	# plot: tlP E vs. theta
	fig, ax = plt.subplots()
	my_plot(ax,array_energy[:,0],array_energy[:,1]*mtlP,{'linestyle':'-','color':'#A82F30'})
	ax.set_xlabel(r'$\theta_{t lP}$ (lab, deg)',fontsize=12)
	ax.set_ylabel('Energy (MeV)',fontsize=12)
	ax.tick_params(direction='in',top=True,right=True) #adds tick marks to top & right
	#ax.legend(loc="upper right",fontsize=12)
	fig.savefig(dirstr+"plot-E-theta-tlP_41K_"+rxntag+thicktag+lvltag+".pdf")
	fig.savefig(dirstr+"plot-E-theta-tlP_41K_"+rxntag+thicktag+lvltag+".png")

	print("Finished LISE plots for 41K: \n rxn = %s \n target thickness = %s \n ex. state = %s" % (rxntag,thicktag,lvltag))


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
