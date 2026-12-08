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

# sigma0
sigma0 = params["sigma0"]

# de
de = params["de"]

Rl = de / np.sqrt(sigma0)

print(Rl)

# Number of tracked particles
Ntracked = params["Nparticles_tracked"]

# Total number of time steps
NT = params["NT"]

# Load time step
dt = np.loadtxt(path_to_run + "data/dt.dat")

# Load the spatial grid
x = np.loadtxt(path_to_run + "data/x.dat")
y = np.loadtxt(path_to_run + "data/y.dat")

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

plt.rcParams['axes.linewidth'] = 2.5    # cadre
plt.rcParams['grid.linewidth'] = 1.5    # grille

for it in range(0, NT, fdump):

    print(it, "/", NT)

    # Load density
    electrons = np.fromfile(path_to_run + "data/densities/density_electrons"+str(it)+".zpp", dtype=np.float64)
    electrons = electrons.reshape((len(x), len(y))).T

    # Load Ey
    Ey = np.fromfile(path_to_run + "data/fields/Ey"+str(it)+".zpp", dtype=np.float64)
    Ey = Ey.reshape((len(x), len(y))).T

    itmin = it - Npositions

    if (itmin < 0): itmin = 0

    itmax = it

    fig, ax = plt.subplots()

    X, Y = np.meshgrid(x, y)

    #plt.pcolormesh(x+0.5, y+0.5, electrons, cmap='binary', alpha=0.5, vmin=0.0, vmax=0.0001)
    plt.scatter(X, Y, c=Ey, cmap='PiYG', s=80, vmin=-0.01, vmax=0.01)

    for i in range(Ntracked):

        xpart = data[i, 0, itmin:itmax]
        ypart = data[i, 1, itmin:itmax]

        if (coordinates == "spherical"):
            rpart = xpart
            thetapart = ypart
            # Convert to Cartesian coordinates for plotting
            xpart = rpart * np.sin(thetapart)
            ypart = rpart * np.cos(thetapart)

        # Insert NaN at discontinuities
        dist = np.hypot(np.diff(xpart), np.diff(ypart))
        breaks = np.where(dist >= 4)[0] + 1
        xpart = np.insert(xpart, breaks, np.nan)
        ypart = np.insert(ypart, breaks, np.nan)

        #plt.plot(xpart, ypart, lw = 2, color="blue")
        n = len(xpart)
        alphas = np.linspace(0.05, 1.0, n) # du plus transparent au plus opaque
        colors = np.column_stack([np.zeros(n), np.zeros(n), np.ones(n), alphas])  # bleu en RGBA

        plt.scatter(xpart, ypart, c=colors, s=10)

    plt.axis('scaled')
    plt.xlim([xmin, xmax])
    plt.ylim([ymin, ymax])
    plt.xlabel(r'$x$', fontsize = 30)
    plt.ylabel(r'$y$', fontsize = 30)

    ax.set_xticks(np.arange(np.floor(xmin), np.ceil(xmax) + 1, 1))
    ax.set_yticks(np.arange(np.floor(ymin), np.ceil(ymax) + 1, 1))
    plt.grid()
    ax.tick_params(labelbottom=False, labelleft=False)

    # Save snapshot to disk
    fig.set_size_inches(12,12)
    plt.savefig(path_to_run + "snapshots/track" + str(it) + ".png", bbox_inches='tight', dpi=100)
    plt.close()

    #plt.show()
