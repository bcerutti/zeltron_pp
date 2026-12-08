import h5py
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

# Radius of the event horizon
rh = 1.0 + np.sqrt(1.0 - spin * spin)

# Set the maximal flux
flux_max = 100.0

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

# Find the last available magnetic field dump
fields_dir = path_to_run + "data/fields"
steps = [int(name[2:-4]) for name in os.listdir(fields_dir)
         if name.startswith("Bx") and name.endswith(".zpp")
         and name[2:-4].isdecimal() and path.isfile(path.join(fields_dir, name))]
if not steps:
    raise FileNotFoundError(f"No Bx<time step>.zpp files found in {fields_dir}")
if fdump <= 0 or max(steps) % fdump != 0:
    raise ValueError("The last Bx dump is incompatible with dump_frequency")
itmax = max(steps) // fdump + 1

time = np.empty(itmax)

# Create an array for the BH flux time series
fluxt = 0.0 * time

# Loop over all dumps
for it in range(0, itmax):
    
    sit = int(it * fdump)
    print(sit, "/", NT)
    time[it] = (sit * dt)

    title_time = str(round(time[it],2))
    
    #=================================================================================
    # Load the radial magnetic field B^r
    Br = np.fromfile(path_to_run + "data/fields/Bx"+str(sit)+".zpp", dtype=np.float64)

    # Reshape the data into a 2D array
    Br = Br.reshape((len(x), len(y))).T

    #=====================================================================
    # Compute the magnetic flux on the black hole event horizon
    # Determine first the location of the horizon
    irx = (np.where(r > 1.0*rh)[0])[0]
        
    fluxt[it] = scipy.integrate.simpson(np.abs(sqrt_h[:,irx] * Br[:,irx]), x=theta) / (2.0 * B0)

#=====================================================================
# Save flux to disk

hf=h5py.File(path_to_run + "data/BH_flux.h5",'w')
hf.create_dataset('flux',data=fluxt)
hf.create_dataset('time',data=time)
hf.close()

#=====================================================================
# Plot the flux as function of time

fig_flux = plt.figure(6)
        
plt.plot(time,fluxt, color='blue')
plt.xlabel(r'$ct/r_g$')
plt.ylabel(r'$\Phi_H/2\pi B_0 r^2_g$')
plt.xlim([0.0, itmax * fdump * dt])
plt.ylim([0.0,flux_max])

# Save snapshot to disk
fig_flux.set_size_inches(15,5)
plt.savefig(path_to_run + "snapshots/BH_flux.png", bbox_inches='tight', dpi=100)
plt.show()
plt.close()
