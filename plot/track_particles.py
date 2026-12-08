import numpy as np
import matplotlib.pyplot as plt
import os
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

#=================================================================================
# Plot all trajectories
#=================================================================================

for i in range(Ntracked):

    xpart = data[i, 0, :]
    ypart = data[i, 1, :]

    if (coordinates == "spherical"):
        rpart = xpart
        thetapart = ypart
        # Convert to Cartesian coordinates for plotting
        xpart = rpart * np.sin(thetapart)
        ypart = rpart * np.cos(thetapart)

    tag   = data[i, 7, :]

    plt.scatter(xpart, ypart, s=0.1)

plt.axis('scaled')
plt.xlim([xmin, xmax])
plt.ylim([ymin, ymax])
plt.xlabel(r'$x$')
plt.ylabel(r'$y$')

plt.show()
