import numpy as np
import matplotlib.pyplot as plt


#===============================================================================
# Number of nodes
Nnodes = [2.0 ** i for i in range(0, 9)]

# Number of particles per nodes
N0 = 4096. * 4096. * 32. * 2. # 4096*4096 cells * 32 PPC * 2 species for 1 node

# Total number of particles
Npart = [nodes * N0 for nodes in Nnodes]

#===============================================================================
# Paths to process

paths = {
    "SR": "MI250/scaling_SR/",
    "GR": "MI250/scaling_GR/",
}

colors = {
    "SR": "blue",
    "GR": "red",
}


#===============================================================================
# Time interval used to compute the mean

tmin = 1
tmax = 10


#===============================================================================
# Load data and compute performances

performances = {}

for path_type, path in paths.items():
    performances[path_type] = []

    for i, nodes in enumerate(Nnodes):
        timing_file = "{}/data{}/timing.dat".format(
            path.rstrip("/"),
            int(nodes),
        )

        timing_data = np.loadtxt(timing_file)

        mean_time = np.mean(
            timing_data[tmin:tmax, 1]
        )

        performance = Npart[i] / mean_time
        performances[path_type].append(performance)


#===============================================================================
# Plot

fig = plt.figure(1)

for path_type, performance in performances.items():
    color = colors.get(path_type, None)

    plt.plot(
        Nnodes,
        performance,
        color=color,
        linewidth=2,
        marker="x",
        label="MI250 @Adastra ({})".format(path_type),
    )


plt.ylim([1e8, 3e11])
plt.xlim([0.9, 3e2])

plt.xscale("log")
plt.yscale("log")

plt.xlabel("#Nodes", fontsize=18)
plt.ylabel("Performance (# particles/s)", fontsize=18)

plt.legend(fontsize=16)
plt.title("Weak scaling of Zeltron++", fontsize=20)

plt.tight_layout()

fig.set_size_inches(8, 6)
fig.savefig("weak.pdf")

plt.show()


#===============================================================================
# Comparison between SR and GR

if "SR" in performances and "GR" in performances:
    ratio = performances["GR"][1] / performances["SR"][1]
    print(ratio)
