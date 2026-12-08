import numpy as np
import math
import matplotlib.pyplot as plt
import configparser
import os.path
from os import path
from read_params import read_input_parameters

# Define the path to your run
path_to_run = "../run/"

# Read the input parameters from the file
params = read_input_parameters(path_to_run + "input_parameters.ini")

# Data dumping frequency
fdump = params["dump_frequency"]

# Total number of time steps
NT = params["NT"]

# Load the spatial grid
x = np.loadtxt(path_to_run + "data/x.dat")
y = np.loadtxt(path_to_run + "data/y.dat")

# Check existence of the "snapshots" directory
check_dir = path.isdir(path_to_run + "snapshots")

# Otherwise create one
if (check_dir == False):
    os.mkdir(path_to_run + "snapshots")

# Loop over all dumps
for it in range(fdump,NT,fdump):

    sit = int(it)
    print(sit, "/", NT)

    #=================================================================================
    # Load the particles
    electrons = np.fromfile(path_to_run + "data/particles/electrons"+str(sit)+".zpp", dtype=np.float64)
    ions      = np.fromfile(path_to_run + "data/particles/ions"+str(sit)+".zpp", dtype=np.float64)

    # Reshape the data into a 2D array
    electrons = electrons.reshape((-1, 7))
    ions = ions.reshape((-1, 7))

    xel = electrons[:,0]
    yel = electrons[:,1]

    xio = ions[:,0]
    yio = ions[:,1]

    #====================================================================
    # Plotting the particles
    #====================================================================

    fig1 = plt.figure(1)

    # Electrons
    plt.subplot(121)
    plt.title("Electrons")
    plt.scatter(xel,yel)
    plt.xlim([np.min(x),np.max(x)])
    plt.ylim([np.min(y),np.max(y)])
    plt.xlabel(r'$x$')
    plt.ylabel(r'$y$')
    plt.axis('scaled')
        
    # Ions
    plt.subplot(122)
    plt.title("Ions")
    plt.scatter(xio,yio)
    plt.xlim([np.min(x),np.max(x)])
    plt.ylim([np.min(y),np.max(y)])
    plt.xlabel(r'$x$')
    plt.ylabel(r'$y$')
    plt.axis('scaled')

    plt.show()
