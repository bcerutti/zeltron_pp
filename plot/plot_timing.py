import numpy as np
import math
import matplotlib.pyplot as plt
import os.path
from os import path

plt.figure()

# Define the path to your run
path_to_run = "../run/"

# Load timing data
timing=np.loadtxt(path_to_run + "data/timing.dat")

timestep = timing[:,0]
tstep    = timing[:,1]
tpush    = timing[:,2]
tfield   = timing[:,3]
tmpi     = timing[:,4]

plt.plot(timestep, tstep  , lw=2, color='black', label='Total')
plt.plot(timestep, tpush  , lw=1, color='blue' , label='Pusher & deposition')
plt.plot(timestep, tfield , lw=1, color='green', label='Maxwell')
plt.plot(timestep, tmpi   , lw=1, color='red'  , label='MPI')

plt.xlabel('# Time step')
plt.ylabel("Time (seconds)")

plt.legend(loc=1)

plt.show()


