##############################
Host and device
##############################

Current accelerated supercomputers are heterogeneous systems, 
meaning that they are composed of CPUs, that we will refer to as the "**host**",
and one or more accelerating units, in most cases GPUs, that we will refer to as the "**device**".
If your system is only composed of CPUs, they will play the role of both the host and the device.
The role of the host is to orchestrate the overall execution of the program,
while the role of the device is to perform the main computation workload.

In heterogeneous systems, the host and the device have their own memory and execution spaces,
meaning that they cannot directly access each other's memory.
This has important consequences for the design of the code, 
because we must explicitly distinguish instructions and data that are visible to the host from those that are visible to the device.
We will refer to the "**host space**" and the "**device space**" to designate the memory and execution spaces of the host and device, respectively.

With these distinctions in mind, we can now move on to the definition of arrays in Zeltron++.