##############################
For developers
##############################

If you are an advanced user and you would like to modify the source code, add new features and setups,
and contribute to the development of Zeltron++, this section is for you!
It is meant to provide a brief overview of the structure of the source code and the main components of Zeltron++.

We will first introduce the two main concepts of parallel programming that are used in Zeltron++:
(1) efficient loop parallelization thanks to the use of the Kokkos library, and 
(2) domain decomposition for parallelization across multiple CPU cores and GPUs.
We will then describe the main C++ classes and structures used in the code.
Finally, we will provide some guidelines for adding new features and setups to Zeltron++.

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   spaces
   arrays
   kernels
   grids
   classes
   utilities
   contribute
