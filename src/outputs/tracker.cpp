//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "outputs/tracker.hpp"
#include <cstring>
#include <fstream>

//************************************************************************************//
// The constructor
//************************************************************************************//
Tracker::Tracker(Mpi *mpi, Particles *particles) : m_mpi(mpi), m_particles(particles)
{

    // Load the number of tracked particles
    int Ntracked       = params.Nparticles_tracked;
    int Ntracked_data  = this->m_particles->Ntracked_data;
    int dump_frequency = params.dump_frequency;

    // Allocate the tracked tags on the host
    this->tracked_tags_host = ZeltronHostArray1D<uint64_t>("tracked_tags_host", Ntracked);

    // Allocate the map of tracked tags to their indices
    this->tracked_tags_map.reserve(Ntracked);

    // Allocate the tracked data on the host
    if (mpi->prank == 0) {
        // Process 0 will manage the global tracked data...
        this->tracked_data_host   = ZeltronHostArray3D<double>("tracked_data_time_host", Ntracked, Ntracked_data, dump_frequency);
        this->tracked_data_buffer = ZeltronHostArray3D<double>("tracked_data_buffer", Ntracked, Ntracked_data, dump_frequency);
    } else {
        // ...thus no need to allocate it on other processes
        this->tracked_data_host   = ZeltronHostArray3D<double>("tracked_data_time_host", 0, 0, 0);
        this->tracked_data_buffer = ZeltronHostArray3D<double>("tracked_data_buffer", 0, 0, 0);
    }

}

//************************************************************************************//
// Initialize the particle tags and generate the list of tracked particles
//************************************************************************************//
void Tracker::initialize(std::string const &filename, const int it)
{

if (it == this->int_time_track)
{

    // Load the particles
    auto m_particles = this->m_particles->m_particles;

    // Load the number of particles per MPI process (without the safety factor)
    int NP = this->m_particles->m_NP;

    // Load the tracked tags
    auto tracked_tags      = this->m_particles->tracked_tags;
    auto tracked_tags_host = this->tracked_tags_host;

    //-------------------------------------------------------//
    // Step 1: Generate the list of particle tags to track
    //-------------------------------------------------------//
    
    // Get the total number of particles across all MPI processes (per species)
    uint64_t NP_total = this->m_particles->total_number_particles();

    if (m_mpi->prank == 0)
    {
        
        // Initialize the random number pool
        auto rand_pool = generate_random_pool(m_mpi->prank, params.seed);

        zeltron_for("generate_tracked_tags", 0, tracked_tags.extent(0), KOKKOS_LAMBDA(int i) {
            
            // Generate a random number
            auto rand_gen = rand_pool.get_state();

            // Generate random unique tags to be tracked
            tracked_tags(i) = 1 + static_cast<uint64_t>(rand_gen.drand() * (NP_total - 1)); // Note: starting from 1
            
            rand_pool.free_state(rand_gen);
        });

    }

    // Broadcast the tracked tags from proc 0 to all MPI processes
    #ifdef WITH_MPI
    MPI_Bcast(tracked_tags.data(), tracked_tags.extent(0), MPI_UINT64_T, 0, MPI_COMM_WORLD);
    #endif

    // Store the tracked tags into an unordered map
    this->tracked_tags_map.clear();
    Kokkos::deep_copy(tracked_tags_host, tracked_tags);

    for (int i = 0; i < tracked_tags_host.extent(0); ++i) {
        this->tracked_tags_map[tracked_tags_host(i)] = i;
    }

    //-------------------------------------------------------//
    // Step 2: Write the tracked tags to disk
    //-------------------------------------------------------//
    
    if (m_mpi->prank == 0)
    {
        std::ofstream tags_file("./data/tracker/" + filename + ".dat");
        for (int i = 0; i < tracked_tags_host.extent(0); ++i) {
            tags_file << tracked_tags_host(i) << "\n";
        }
        tags_file.close();
    }

    //-------------------------------------------------------//
    // Step 3: Set the tags for the tracked particles ONLY.
    // If not tracked, the particle tag is set to zero.
    //-------------------------------------------------------//

    // Computation of the offset for each MPI process
    uint64_t offset = 0;
    
    #ifdef WITH_MPI
    uint64_t NP_uint64 = static_cast<uint64_t>(NP);
    MPI_Exscan(&NP_uint64, &offset, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
    #endif

    zeltron_for("generate_tags", 0, NP, KOKKOS_LAMBDA(int i) {
        
        uint64_t my_tag = (offset + 1) + static_cast<uint64_t>(i); // Note: starting from 1
        bool is_tracked = false;

        // Check if the particle is in the list of tracked tags
        for (int j = 0; j < tracked_tags.extent(0); ++j) {
            if (tracked_tags(j) == my_tag) {
                is_tracked = true;
                break;
            }
        }

        if (is_tracked) {
            m_particles(i, 7) = static_cast<double>(my_tag); // Tracked tag
        } else {
            m_particles(i, 7) = 0.0; // otherwise set tag to zero
        }
    });

}

}

//************************************************************************************//
// Merge the LOCAL tracked data across all MPI processes into the GLOBAL tracked data managed by process 0
//************************************************************************************//
void Tracker::merge_tracked_data(const ZeltronArray2D<double> &local_data, ZeltronArray1D<int> &local_counter, ZeltronArray3D<double> &global_data_time,
                                 const int it, int psize, int prank)
{

    // Reshape time_track parameter to match a dump frequency
    // Redefine here because this function is static and thus cannot access the class member
    int int_time_track = int(params.time_track / params.dump_frequency) * params.dump_frequency + 1;

    if (it >= int_time_track)
    {

    // Compute the time index
    int time_index = (it - int_time_track) % params.dump_frequency;

    #ifdef WITH_MPI

        // Define the global data array
        auto global_data = ZeltronArray2D<double>("tracked_data_global", local_data.extent(0), local_data.extent(1));

        // Size of the tracked data per MPI process
        ZeltronHostArray1D<int> local_counter_host("local_counter_host", 1);
        Kokkos::deep_copy(local_counter_host, local_counter);

        int local_size = local_counter_host(0) * local_data.extent(1);

        // Gather the local size per process on process 0
        std::vector<int> local_sizes(psize);
        MPI_Gather(&local_size, 1, MPI_INT, local_sizes.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

        // Initialize the displacements for the gather operation
        std::vector<int> displs(psize, 0);
        if (prank == 0) {
            for (int i = 1; i < psize; ++i)
                displs[i] = displs[i-1] + local_sizes[i-1];
        }

        // Pointer to the write area in the global buffer (only on the master)
        double* global_ptr = nullptr;

        if (prank == 0) {
            global_ptr = global_data.data();
        }

        // Agglomerate the local data into the global buffer on the master
        MPI_Gatherv(local_data.data(), local_size, MPI_DOUBLE,
            global_ptr, local_sizes.data(), displs.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Fill the global data in time
        if (prank == 0)
        {
            // Copy the local data into the global data at the correct time index
            zeltron_for("fill_global_data", 0, local_data.extent(0), 0, local_data.extent(1), KOKKOS_LAMBDA(int i, int j) {
                    global_data_time(i, j, time_index) = global_data(i, j);
            });
        }

    #else // Serial execution

        // Copy the local data into the global data at the correct time index
        zeltron_for("fill_global_data", 0, local_data.extent(0), 0, local_data.extent(1), KOKKOS_LAMBDA(int i, int j) {
            global_data_time(i, j, time_index) = local_data(i, j);
        });

    #endif

    }

}

//************************************************************************************//
// Write the tracked particle data to disk
//************************************************************************************//
void Tracker::dump(ZeltronArray3D<double> &tracked_data, const std::string &filename, const int it)
{

    if (it >= this->int_time_track)
    {

        // Load particle data on the host
        auto tracked_data_host   = this->tracked_data_host;
        auto tracked_tags_map    = this->tracked_tags_map;
        auto tracked_data_buffer = this->tracked_data_buffer;

        if (m_mpi->prank == 0)
        {

            // Copy the tracked data from the device to the host
            Kokkos::deep_copy(tracked_data_host, tracked_data);
            //------------------------------------------------------------//
            // Sort the tracked data by tag before writing to disk

            for (int i = 0; i < params.Nparticles_tracked; i++)
            {
                for (int j = 0; j < tracked_data.extent(1); j++)
                {
                    for (int k = 0; k < params.dump_frequency; k++)
                    {
                        uint64_t tag = static_cast<uint64_t>(tracked_data_host(i, 7, k));
                        int index    = tracked_tags_map[tag];
                        tracked_data_buffer(index, j, k) = tracked_data_host(i, j, k);
                    }
                }
            }
            //------------------------------------------------------------//

            // Define the file name
            std::string full_filename = "./data/tracker/" + filename + ".zpp";

            // Open the file
            std::ofstream file(full_filename, std::ios::app | std::ios::binary);

            // Write the tracked data to the file
            file.write(reinterpret_cast<char*>(tracked_data_buffer.data()), tracked_data_buffer.size() * sizeof(double));

            // Close the file
            file.close();

        }

        // Wait for the file to be written
        Kokkos::fence();

        // Reinitialize the tracked data
        Kokkos::deep_copy(tracked_data, 0);
        Kokkos::deep_copy(this->tracked_data_buffer, 0);

    }

}

//************************************************************************************//
// Restore the list of tracked particles from a file after simulation restart
//************************************************************************************//
void Tracker::restore(const std::string &filename)
{

    // Load the tracked tags
    auto tracked_tags_host = this->tracked_tags_host;

    if (m_mpi->prank == 0)
    {

        // Read the file and fill tracked_tags_host
        std::string full_filename = "./data/tracker/" + filename + ".dat";
        std::ifstream infile(full_filename);

        for (int i = 0; i < tracked_tags_host.extent(0); ++i) {
            infile >> tracked_tags_host(i);
        }

        // Close the file
        infile.close();

       // Fill the tracked_tags_map
       for (int i = 0; i < tracked_tags_host.extent(0); ++i) {
           this->tracked_tags_map[tracked_tags_host(i)] = i;
       }
    
    }

}

//************************************************************************************//
// The destructor
//************************************************************************************//
Tracker::~Tracker()
{
    
}
