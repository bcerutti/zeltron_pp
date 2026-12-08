import numpy as np
import math
import matplotlib.pyplot as plt
import configparser
import os.path
from os import path
from read_params import read_input_parameters
import warnings

# Define the path to your run
path_to_run = "../run/"

# Ignore warnings from matplotlib
warnings.filterwarnings("ignore", category=UserWarning)

# Read the input parameters from the file
params = read_input_parameters(path_to_run + "input_parameters.ini")

# plot densities?
do_densities = params["dump_densities"]

# plot fields?
do_fields = params["dump_fields"]

# plot currents?
do_currents = params["dump_currents"]

# plot bulk speeds?
do_bulk = params["dump_particle_fluxes"] 

# Check divergence
do_divergences = params["dump_divergences"]

# Data dumping frequency
fdump = params["dump_frequency"]

# Total number of time steps
NT = params["NT"]

# Skindepth
de = params["de"]

# Fiducial plasma density
n0 = 1./(4.*math.pi*de*de)

# Value range for the fields
fmax = 0.5

# Value range for the currents
jmax = 0.1

# Value range for the densities
dmin = 0.0
dmax = 3.0

# Value range for the bulk speeds
bmax = 0.5
gmax = 5.

cmap1 = "seismic"
cmap2 = "plasma"
cmap3 = "PiYG"
cmap4 = "jet"

# Load the spatial grid
x = np.loadtxt(path_to_run + "data/x.dat")

# Load the energy grid
u = np.loadtxt(path_to_run + "data/u.dat")

# Check existence of the "snapshots" directory
check_dir = path.isdir(path_to_run + "snapshots")

# Otherwise create one
if (check_dir == False):
    os.mkdir(path_to_run + "snapshots")

# Loop over all dumps
for it in range(0,NT,fdump):
    
    sit = int(it)
    print(sit, "/", NT)
    
    #=================================================================================
    
    if (do_fields):
        # Load the fields
        Ex = np.fromfile(path_to_run + "data/fields/Ex"+str(sit)+".zpp", dtype=np.float64)
        Ey = np.fromfile(path_to_run + "data/fields/Ey"+str(sit)+".zpp", dtype=np.float64)
        Ez = np.fromfile(path_to_run + "data/fields/Ez"+str(sit)+".zpp", dtype=np.float64)
        Bx = np.fromfile(path_to_run + "data/fields/Bx"+str(sit)+".zpp", dtype=np.float64)
        By = np.fromfile(path_to_run + "data/fields/By"+str(sit)+".zpp", dtype=np.float64)
        Bz = np.fromfile(path_to_run + "data/fields/Bz"+str(sit)+".zpp", dtype=np.float64)

    #=================================================================================

    if (do_currents):
        # Load the currents
        Jx  = np.fromfile(path_to_run + "data/currents/Jx"+str(sit)+".zpp", dtype=np.float64)
        Jy  = np.fromfile(path_to_run + "data/currents/Jy"+str(sit)+".zpp", dtype=np.float64)
        Jz  = np.fromfile(path_to_run + "data/currents/Jz"+str(sit)+".zpp", dtype=np.float64)

    #=================================================================================

    if (do_divergences):
        # Load the divergence of the fields
        divB  = np.fromfile(path_to_run + "data/divergences/divB"+str(sit)+".zpp", dtype=np.float64)
        divE  = np.fromfile(path_to_run + "data/divergences/divE"+str(sit)+".zpp", dtype=np.float64)
        # Load the charge density
        rho = np.fromfile(path_to_run + "data/currents/rho"+str(sit)+".zpp", dtype=np.float64)

    #=================================================================================

    if (do_densities or do_bulk):
        # Load the densities
        electrons = np.fromfile(path_to_run + "data/densities/density_electrons"+str(sit)+".zpp", dtype=np.float64)
        ions      = np.fromfile(path_to_run + "data/densities/density_ions"+str(sit)+".zpp", dtype=np.float64)

        # Load the particle spectrum
        spectrum_electrons = np.loadtxt(path_to_run + "data/spectra/spectrum_electrons"+str(sit)+".dat")
        spectrum_ions      = np.loadtxt(path_to_run + "data/spectra/spectrum_ions"+str(sit)+".dat")

    #=================================================================================
    if (do_bulk):

        # Load the particle fluxes and energy densities
        # Electrons
        Uee = np.fromfile(path_to_run + "data/fluxes/energy_density_electrons"+str(sit)+".zpp", dtype=np.float64)
        Fxe = np.fromfile(path_to_run + "data/fluxes/flux_X_electrons"+str(sit)+".zpp", dtype=np.float64)
        Fye = np.fromfile(path_to_run + "data/fluxes/flux_Y_electrons"+str(sit)+".zpp", dtype=np.float64)
        Fze = np.fromfile(path_to_run + "data/fluxes/flux_Z_electrons"+str(sit)+".zpp", dtype=np.float64)
        # Ions
        Uei = np.fromfile(path_to_run + "data/fluxes/energy_density_ions"+str(sit)+".zpp", dtype=np.float64)
        Fxi = np.fromfile(path_to_run + "data/fluxes/flux_X_ions"+str(sit)+".zpp", dtype=np.float64)
        Fyi = np.fromfile(path_to_run + "data/fluxes/flux_Y_ions"+str(sit)+".zpp", dtype=np.float64)
        Fzi = np.fromfile(path_to_run + "data/fluxes/flux_Z_ions"+str(sit)+".zpp", dtype=np.float64)

        # Compute the bulk speeds and average energies
        with np.errstate(divide='ignore', invalid='ignore'):
            Ue    = (Uee+Uei)
            bulkx = (Fxe+Fxi)
            bulky = (Fye+Fyi)
            bulkz = (Fze+Fzi)

    #====================================================================
    # Plotting the data
    #====================================================================
    
    # The fields
    if (do_fields):

        fig1 = plt.figure(1)

        # Load fields to plot
        fields_to_plot = [Ex, Ey, Ez, Bx, By, Bz]
        labels = [r"$E_x$",r"$E_y$",r"$E_z$",r"$B_x$",r"$B_y$",r"$B_z$"]
        
        for i in range(0,len(fields_to_plot)):
            
            ipanel=231+i
            
            plt.subplot(ipanel)
            plt.plot(x,fields_to_plot[i])
            plt.xlim([np.min(x),np.max(x)])
            plt.ylim([-fmax,fmax])
            plt.xlabel(r'$x$')
            plt.ylabel(labels[i])
        
        # Save snapshot to disk
        fig1.set_size_inches(16,8)
        plt.savefig(path_to_run + "snapshots/fields" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()

    #====================================================================
    # The currents
    if (do_currents):

        fig2 = plt.figure(2)

        # Load currents to plot
        currents_to_plot = [Jx, Jy, Jz, (ions-electrons)]
        labels = [r"$\sqrt{h}J^x$",r"$\sqrt{h}J^y$",r"$\sqrt{h}J^z$",r"$\rho$"]

        for i in range(0,len(currents_to_plot)):

            ipanel=141+i

            plt.subplot(ipanel)
            plt.plot(x,currents_to_plot[i])
            plt.xlim([np.min(x),np.max(x)])
            plt.ylim([-jmax,jmax])
            plt.xlabel(r'$x$')
            plt.ylabel(labels[i])

        # Save snapshot to disk
        fig2.set_size_inches(22,5)
        plt.savefig(path_to_run + "snapshots/currents" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()

    #====================================================================
    # The densities
    
    if (do_densities):
    
        fig3 = plt.figure(3)

        plt.subplot(131)
        plt.plot(x,electrons/n0)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([dmin,dmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$n_e/n_0$')

        plt.subplot(132)
        plt.plot(x,ions/n0)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([dmin,dmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$n_i/n_0$')

        plt.subplot(133)
        plt.title("Spectra")
        plt.plot(u, u*spectrum_electrons, lw=2, color='blue', label="electrons")
        plt.plot(u, u*spectrum_ions, lw=2, color='red', label="ions")
        plt.xscale("log")
        plt.yscale("log")
        plt.xlabel(r'$u$')
        plt.ylabel(r'$u (dN/du)$')
        plt.legend()
        
        # Save snapshot to disk
        fig3.set_size_inches(22,5)
        plt.savefig(path_to_run + "snapshots/densities" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()

    #====================================================================
    # The bulk velocities

    if (do_bulk):

        fig4 = plt.figure(4)

        plt.subplot(141)
        plt.plot(x,Ue,vmin=1.,vmax=gmax,cmap=cmap4)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([1.0,gmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$\langle\gamma\rangle$")

        plt.subplot(142)
        plt.plot(x,bulkx,vmin=-bmax,vmax=bmax,cmap=cmap3)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([-bmax,bmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$V_x$")

        plt.subplot(143)
        plt.plot(x,bulky,vmin=-bmax,vmax=bmax,cmap=cmap3)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([-bmax,bmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$V_y$")

        plt.subplot(144)
        plt.plot(x,bulkz,vmin=-bmax,vmax=bmax,cmap=cmap3)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([-bmax,bmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$V_z$")

        # Save snapshot to disk
        fig4.set_size_inches(24,4)
        plt.savefig(path_to_run + "snapshots/bulk" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()

    #====================================================================
    # The divergences

    if (do_divergences):

        fig5 = plt.figure(5)

        plt.subplot(121)
        plt.plot(x,divB)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([-1e-14,1e-14])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$\mathbf{\nabla\cdot B}$")

        plt.subplot(122)
        plt.plot(x,divE-4.*math.pi*rho)
        plt.xlim([np.min(x),np.max(x)])
        plt.ylim([-1e-14,1e-14])
        plt.xlabel(r'$x$')
        plt.ylabel(r"$\mathbf{\nabla\cdot E}-4\pi\sqrt{h}\rho$")

        # Save snapshot to disk
        fig5.set_size_inches(12,5)
        plt.savefig(path_to_run + "snapshots/divergence" + str(sit) + ".png",bbox_inches='tight',dpi=100)
        plt.close()

