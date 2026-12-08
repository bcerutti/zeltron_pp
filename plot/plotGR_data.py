import numpy as np
import math
import matplotlib.pyplot as plt
import scipy.integrate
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

# Coordinates
coordinates = params["coordinates"]

# Black hole spin
spin = params["spin"]

# plot densities?
do_densities = params["dump_densities"]

# plot fields?
do_fields = params["dump_fields"]

# plot currents?
do_currents = params["dump_currents"]

# Check divergence
do_divergences = params["dump_divergences"]

# Data dumping frequency
fdump = params["dump_frequency"]

# Total number of time steps
NT = params["NT"]

# Skindepth
de = params["de"]

# sigma0
sigma0 = params["sigma0"]

# B0
B0 = np.sqrt(sigma0) / de;

# Fiducial plasma density
n0 = 1./(4.*math.pi*de*de)

# Radius of the event horizon
rh = 1.0 + np.sqrt(1.0 - spin * spin)

# Value range for the densities
dmin = 0.0
dmax = 2.0

# Value range for the fields
fmax = 0.5

# Value range for the currents
jmax = 50.0 * n0

# Maximal radial plotting range
rmax = 4.0

# Set color palette
cmap1 = "seismic"
cmap2 = "plasma"
cmap3 = "PiYG"
cmap4 = "jet"

# Set line width for contours
lwidth = 1.0

# Set number of contours
ncontours = 50

# Set the maximal flux
flux_max = 10.0

# Load the spatial grid
x = np.loadtxt(path_to_run + "data/x.dat")
y = np.loadtxt(path_to_run + "data/y.dat")

# Load the time step
dt = np.loadtxt(path_to_run + "data/dt.dat")

# Remap if spherical coordinates
if (coordinates == "spherical_KS"):
    r = x
    theta = y
    # Convert to Cartesian coordinates for plotting
    X, Y = np.meshgrid(x, y)
    x = X * np.sin(Y)
    y = X * np.cos(Y)
    # Ergosphere radius
    rerg = 1.0 + np.sqrt(1.0 - spin * spin * (np.cos(theta))**2.0)
    
    # metric elements
    rho2 = x * x + (spin * np.cos(y))**2. + 1e-10
    zKS = 2.* x / rho2
    alpha = 1. / np.sqrt(1. + zKS)
    sqrt_h = rho2 * np.sin(y) / alpha

# Load the energy grid
u = np.loadtxt(path_to_run + "data/u.dat")

# Check existence of the "snapshots" directory
check_dir = path.isdir(path_to_run + "snapshots")

# Otherwise create one
if (check_dir == False):
    os.mkdir(path_to_run + "snapshots")

time = np.empty(int(NT/fdump))

# Create an array for the BH flux time series
fluxt = 0.0 * time

# Loop over all dumps
for it in range(0, int(NT/fdump)):
    
    sit = int(it * fdump)
    print(sit, "/", NT)
    time[it] = (sit * dt)

    title_time = str(round(time[it],2))
    
    #=================================================================================
    
    if (do_fields):
        # Load the fields
        Dx = np.fromfile(path_to_run + "data/fields/Dx"+str(sit)+".zpp", dtype=np.float64)
        Dy = np.fromfile(path_to_run + "data/fields/Dy"+str(sit)+".zpp", dtype=np.float64)
        Dz = np.fromfile(path_to_run + "data/fields/Dz"+str(sit)+".zpp", dtype=np.float64)
        Bx = np.fromfile(path_to_run + "data/fields/Bx"+str(sit)+".zpp", dtype=np.float64)
        By = np.fromfile(path_to_run + "data/fields/By"+str(sit)+".zpp", dtype=np.float64)
        Bz = np.fromfile(path_to_run + "data/fields/Bz"+str(sit)+".zpp", dtype=np.float64)

        # Reshape the data into a 2D array
        Dx = Dx.reshape((len(x), len(y))).T
        Dy = Dy.reshape((len(x), len(y))).T
        Dz = Dz.reshape((len(x), len(y))).T
        Bx = Bx.reshape((len(x), len(y))).T
        By = By.reshape((len(x), len(y))).T
        Bz = Bz.reshape((len(x), len(y))).T

        # Load the magnetic flux function (for 2D simulations only)
        Psi = np.fromfile(path_to_run + "data/fields/flux_function"+str(sit)+".zpp", dtype=np.float64)
        Psi = Psi.reshape((len(x), len(y))).T

        # Define levels from the initial dump
        if (it == 0):
            levs = np.linspace(np.min(Psi), np.max(Psi), ncontours)

        #=====================================================================
        # Compute the magnetic flux on the black hole event horizon
        # Determine first the location of the horizon
        irx = (np.where(r > 1.0*rh)[0])[0]
        
        fluxt[it] = scipy.integrate.simpson(np.abs(sqrt_h[:,irx] * Bx[:,irx]), x=theta) / (2.0 * B0)

    #=================================================================================

    if (do_currents):
        # Load the currents
        Jx  = np.fromfile(path_to_run + "data/currents/Jx"+str(sit)+".zpp", dtype=np.float64)
        Jy  = np.fromfile(path_to_run + "data/currents/Jy"+str(sit)+".zpp", dtype=np.float64)
        Jz  = np.fromfile(path_to_run + "data/currents/Jz"+str(sit)+".zpp", dtype=np.float64)

        # Reshape the data into a 2D array
        Jx  = Jx.reshape((len(x), len(y))).T
        Jy  = Jy.reshape((len(x), len(y))).T
        Jz  = Jz.reshape((len(x), len(y))).T

    #=================================================================================

    if (do_divergences):
        # Load the divergence of the fields
        divB  = np.fromfile(path_to_run + "data/divergences/divB"+str(sit)+".zpp", dtype=np.float64)
        divD  = np.fromfile(path_to_run + "data/divergences/divD"+str(sit)+".zpp", dtype=np.float64)
        # Load the charge density
        rho = np.fromfile(path_to_run + "data/currents/rho"+str(sit)+".zpp", dtype=np.float64)

        # Reshape the data into a 2D array
        divB = divB.reshape((len(x), len(y))).T
        divD = divD.reshape((len(x), len(y))).T
        rho  =  rho.reshape((len(x), len(y))).T

    #=================================================================================

    if (do_densities):
        # Load the densities
        electrons = np.fromfile(path_to_run + "data/densities/density_electrons"+str(sit)+".zpp", dtype=np.float64)
        ions      = np.fromfile(path_to_run + "data/densities/density_ions"+str(sit)+".zpp", dtype=np.float64)

        # Load the particle spectrum
        spectrum_electrons = np.loadtxt(path_to_run + "data/spectra/spectrum_electrons"+str(sit)+".dat")
        spectrum_ions      = np.loadtxt(path_to_run + "data/spectra/spectrum_ions"+str(sit)+".dat")
        
        # Reshape the data into a 2D array
        electrons = electrons.reshape((len(x), len(y))).T
        ions      =      ions.reshape((len(x), len(y))).T

    #====================================================================
    # Plotting the data
    #====================================================================
    
    # To set the negative contour as solid lines (dashed is default)
    plt.rcParams['contour.negative_linestyle']='solid'

    plt.suptitle(r"$ct/r_g=$"+title_time, fontsize=18)

    # The fields
    if (do_fields):

        fig1 = plt.figure(1)

        # Load fields to plot
        fields_to_plot = [Dx, Dy, Dz, Bx, By, Bz]
        
        labels = [r"$E_x$",r"$E_y$",r"$E_z$",r"$B_x$",r"$B_y$",r"$B_z$"]

        if (coordinates == "spherical_KS"):
            labels = [r"$D^r$",r"$D^\theta$",r"$D^\phi$",r"$B^r$",r"$B^\theta$",r"$B^\phi$"]

        for i in range(0,len(fields_to_plot)):
            
            ipanel=231+i
            
            plt.subplot(ipanel)
            plt.title(labels[i])
            plt.pcolormesh(x, y, fields_to_plot[i]/B0, vmin=-fmax, vmax=fmax, cmap=cmap1)
            plt.colorbar()
            plt.contour(x, y, Psi, levels = levs, linewidths=lwidth, colors='black')
            plt.axis('scaled')
            plt.xlim([0.0, rmax])
            plt.ylim([-rmax, rmax])
            plt.xlabel(r'$x$')
            plt.ylabel(r'$y$')

            if (coordinates == "spherical_KS"):
                plt.plot(rerg*np.sin(theta),rerg*np.cos(theta),color='lightgreen',lw=1,ls='--')
                plt.plot(rh*np.sin(theta),rh*np.cos(theta),color='black',lw=1,ls='--')

        # Save snapshot to disk
        fig1.set_size_inches(16,8)
        plt.savefig(path_to_run + "snapshots/fields" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()
        
        #================================================================
        # The flux on the BH horizon
        
        fig_flux = plt.figure(6)
        
        plt.plot(time[0:it+1],fluxt[0:it+1])
        plt.plot(time[it],fluxt[it],'ro')
        plt.xlabel(r'$ct/r_g$')
        plt.ylabel(r'$\Phi_H/2\pi B_0 r^2_g$')
        plt.xlim([0.0, NT * dt])
        plt.ylim([0.0,flux_max])
        
        # Save snapshot to disk
        fig_flux.set_size_inches(15,5)
        plt.savefig(path_to_run + "snapshots/flux" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()
    
    #====================================================================
    # The currents
    if (do_currents):

        fig2 = plt.figure(2)

        plt.suptitle(r"$ct/r_g=$"+title_time, fontsize=18)

        # Load currents to plot
        currents_to_plot = [Jx, Jy, Jz, (ions-electrons)]
        labels = [r"$\sqrt{h}J^x$",r"$\sqrt{h}J^y$",r"$\sqrt{h}J^z$",r"$\rho$"]

        if (coordinates == "cylindrical"):
            labels = [r"$\sqrt{h}J^Z$",r"$\sqrt{h}J^R$",r"$\sqrt{h}J^\phi$",r"$\rho$"]

        if (coordinates == "spherical"):
            labels = [r"$\sqrt{h}J^r$",r"$\sqrt{h}J^\theta$",r"$\sqrt{h}J^\phi$",r"$\rho$"]

        for i in range(0,len(currents_to_plot)):

            ipanel=141+i

            plt.subplot(ipanel)
            plt.title(labels[i])
            plt.pcolormesh(x, y, currents_to_plot[i], vmin=-jmax, vmax=jmax, cmap=cmap1)
            plt.colorbar()
            plt.contour(x, y, Psi, levels = levs, linewidths=lwidth, colors='white')
            plt.axis('scaled')
            plt.xlim([0.0, rmax])
            plt.ylim([-rmax, rmax])
            plt.xlabel(r'$x$')
            plt.ylabel(r'$y$')

            if (coordinates == "spherical_KS"):
                plt.plot(rerg*np.sin(theta),rerg*np.cos(theta),color='lightgreen',lw=1,ls='--')
                plt.plot(rh*np.sin(theta),rh*np.cos(theta),color='black',lw=1,ls='--')

        # Save snapshot to disk
        fig2.set_size_inches(22,5)
        plt.savefig(path_to_run + "snapshots/currents" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()
    
    #====================================================================
    # The densities
    
    if (do_densities):
    
        fig3 = plt.figure(3)

        plt.suptitle(r"$ct/r_g=$"+title_time, fontsize=18)

        plt.subplot(131)
        plt.title("Electrons")
        plt.pcolormesh(x, y, np.log10(electrons/n0), vmin=dmin, vmax=dmax, cmap=cmap2)
        plt.colorbar()
        plt.contour(x, y, Psi, levels = levs, linewidths=lwidth, colors='white')
        plt.axis('scaled')
        plt.xlim([0.0, rmax])
        plt.ylim([-rmax, rmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$y$')

        if (coordinates == "spherical_KS"):
            plt.plot(rerg*np.sin(theta),rerg*np.cos(theta),color='lightgreen',lw=1,ls='--')
            plt.plot(rh*np.sin(theta),rh*np.cos(theta),color='black',lw=1,ls='--')

        plt.subplot(132)
        plt.title("Ions")
        plt.pcolormesh(x, y, np.log10(ions/n0), vmin=dmin, vmax=dmax, cmap=cmap2)
        plt.colorbar()
        plt.contour(x, y, Psi, levels = levs, linewidths=lwidth, colors='white')
        plt.axis('scaled')
        plt.xlim([0.0, rmax])
        plt.ylim([-rmax, rmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$y$')
        
        if (coordinates == "spherical_KS"):
            plt.plot(rerg*np.sin(theta),rerg*np.cos(theta),color='lightgreen',lw=1,ls='--')
            plt.plot(rh*np.sin(theta),rh*np.cos(theta),color='black',lw=1,ls='--')

        plt.subplot(133)
        plt.title("Spectra")
        plt.plot(u, u*spectrum_electrons, lw=2, color='blue', label="electrons")
        plt.plot(u, u*spectrum_ions, lw=2, color='red', label="ions")
        plt.xscale("log")
        plt.yscale("log")
        plt.ylim([1e-2*np.max(u*spectrum_electrons), 1e1*np.max(u*spectrum_electrons)])
        plt.xlabel(r'$u$')
        plt.ylabel(r'$u (dN/du)$')
        plt.legend()
                
        # Save snapshot to disk
        fig3.set_size_inches(22,5)
        plt.savefig(path_to_run + "snapshots/densities" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()
    
    #====================================================================
    # The divergences

    if (do_divergences):

        fig5 = plt.figure(5)

        plt.suptitle(r"$ct/r_g=$"+title_time, fontsize=18)

        plt.subplot(121)
        plt.title(r"$\mathbf{\nabla\cdot B}$")
        plt.pcolormesh(x, y, divB, cmap=cmap1, vmin=-1e-11, vmax=1e-11)
        plt.colorbar()
        plt.axis('scaled')
        plt.xlim([0.0, rmax])
        plt.ylim([-rmax, rmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$y$')

        plt.subplot(122)
        plt.title(r"$\mathbf{\nabla\cdot D}-4\pi\sqrt{h}\rho$")
        plt.pcolormesh(x, y, divD, cmap=cmap1, vmin=-1e-11, vmax=1e-11)
        plt.colorbar()
        plt.axis('scaled')
        plt.xlim([0.0, rmax])
        plt.ylim([-rmax, rmax])
        plt.xlabel(r'$x$')
        plt.ylabel(r'$y$')

        if (coordinates == "spherical_KS"):
            plt.plot(rerg*np.sin(theta),rerg*np.cos(theta),color='lightgreen',lw=1,ls='--')
            plt.plot(rh*np.sin(theta),rh*np.cos(theta),color='black',lw=1,ls='--')

        # Save snapshot to disk
        fig5.set_size_inches(12,5)
        plt.savefig(path_to_run + "snapshots/divergence" + str(sit) + ".png", bbox_inches='tight', dpi=100)
        plt.close()
