import numpy as np
import matplotlib.pyplot as plt
import os.path
from os import path
from read_params import read_input_parameters

# Define the path to your run
path_to_run = "../run/"

# Read the input parameters from the file
params = read_input_parameters(path_to_run + "input_parameters.ini")

# Coordinates
coordinates = params["coordinates"]

# Spatial range of the simulation
xmin = params["xmin"]
xmax = params["xmax"]
ymin = params["ymin"]
ymax = params["ymax"]

if (coordinates == "spherical"):
    ymin = -xmax
    ymax =  xmax
    xmin =  0.0

# Data dumping frequency
fdump = params["dump_frequency"]

# Number of tracked particles
Ntracked = params["Nparticles_tracked"]

# Total number of time steps
NT = params["NT"]

# Load time step
dt = np.loadtxt(path_to_run + "data/dt.dat")

# Define length of the plotted particle position
Npositions = 10

# Number of particle properties
Nproperties = 14

# Read the particle data
filename = path_to_run + "data/tracker/tracked_electrons.zpp"

# Compute the total number of temporal blocs 
filesize = os.path.getsize(filename)
itemsize = np.dtype(np.float64).itemsize
block_size = Ntracked * Nproperties * fdump
Nblocks = filesize // (block_size * itemsize)
Ntime_total = Nblocks * fdump

# Read and reshape the data into a more convenient format
data = np.fromfile(filename, dtype=np.float64)
data = data.reshape(Nblocks, Ntracked, Nproperties, fdump)
data = np.transpose(data, (1, 2, 0, 3))  # (Ntracked, Nproperties, Nblocks, fdump)
data = data.reshape(Ntracked, Nproperties, Ntime_total)  # (Ntracked, Nproperties, Ntime_total)

# Check existence of the "snapshots" directory
check_dir = path.isdir(path_to_run + "snapshots")

# Otherwise create one
if (check_dir == False):
    os.mkdir(path_to_run + "snapshots")

#=================================================================================
# Plot all trajectories
#=================================================================================

for it in range(0, NT, fdump):

    print(it, "/", NT)

    itmin = it - Npositions

    if (itmin < 0): itmin = 0

    itmax = it

    fig, ax = plt.subplots()

    for i in range(Ntracked):

        xpart = data[i, 0, itmin:itmax]
        ypart = data[i, 1, itmin:itmax]

        ux_part = data[i, 3, itmin:itmax]
        uy_part = data[i, 4, itmin:itmax]
        uz_part = data[i, 5, itmin:itmax]

        gamma = np.sqrt(1.0 + ux_part*ux_part + uy_part*uy_part + uz_part*uz_part)

        if (coordinates == "spherical"):
            rpart = xpart
            thetapart = ypart
            # Convert to Cartesian coordinates for plotting
            xpart = rpart * np.sin(thetapart)
            ypart = rpart * np.cos(thetapart)

        plt.scatter(xpart, ypart, c=gamma, s=5, cmap='jet', vmin=1.0, vmax=5.0)

    plt.colorbar(label=r'$\gamma$')

    plt.axis('scaled')
    plt.xlim([xmin, xmax])
    plt.ylim([ymin, ymax])
    plt.xlabel(r'$x$', fontsize = 20)
    plt.ylabel(r'$y$', fontsize = 20)

    plt.tick_params(axis='both', which='both', labelsize=15)

    # Save snapshot to disk
    fig.set_size_inches(12.5,10)
    plt.savefig(path_to_run + "snapshots/track" + str(it) + ".png", bbox_inches='tight', dpi=100)
    plt.close()

    #plt.show()
