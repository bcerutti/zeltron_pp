import numpy as np
import math
import matplotlib.pyplot as plt
import os.path
from os import path

plt.figure()

# Define the path to your run
path_to_run = "../run/"

# Load energy data
EM_energies    = np.loadtxt(path_to_run + "data/EM_energy.dat")
Ekin_electrons = np.loadtxt(path_to_run + "data/Ekin_electrons.dat")
Ekin_ions      = np.loadtxt(path_to_run + "data/Ekin_ions.dat")

timestep = EM_energies[:,0]
Emag     = EM_energies[:,1]
Eel      = EM_energies[:,2]
Ekine    = Ekin_electrons[:,1]
Ekini    = Ekin_ions[:,1]

# Total energy
Etot = Emag + Eel + Ekine + Ekini

plt.plot(timestep, Emag , lw=2, color='blue' , label=r'$E_{\rm mag}$')
plt.plot(timestep, Eel  , lw=2, color='red'  , label=r'$E_{\rm elec}$')
plt.plot(timestep, Ekine, lw=2, color='green', label=r'$E^{-}_{\rm kin}$')
plt.plot(timestep, Ekini, lw=2, color='green', ls='--', label=r'$E^{+}_{\rm kin}$')
plt.plot(timestep, Etot , lw=2, color='black', label=r'$E_{\rm tot}$')

plt.xlabel('# Time step')

error = (Etot[len(Etot)-1]-Etot[0]) / Etot[0]

plt.title("Relative error: " + str(round(error*100.,2)) + "%")
plt.legend(loc=1)

plt.show()


