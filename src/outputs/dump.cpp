//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "outputs/dump.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Dump::Dump(const Mpi *mpi) : m_mpi(mpi)
{
    
}

//************************************************************************************//
// Find the latest checkpoint time step
//************************************************************************************//
int Dump::find_restart_time()
{

    // check for instance the Bx field file in the checkpoint directory
    std::string base_name = "Bx";
    std::string dir = "checkpoints/fields/";
    std::regex pattern(base_name + R"((\d+)\.zpp)");

    // Initialize the maximum file timestamp
    int max_num = 0;

    for (const auto &entry : std::filesystem::directory_iterator(dir)) 
    {
        if (!entry.is_regular_file()) continue;

        std::smatch match;
        std::string fname = entry.path().filename().string();

        if (std::regex_match(fname, match, pattern)) 
        {
            // Extract the number from the filename
            int num = std::stoi(match[1]);
            if (num > max_num) {
                max_num = num;
            }
        }
    }

    return max_num; // return the latest time step

}

//************************************************************************************//
// Write a timeseries to disk (energies, timestep duration, etc.) and append to the file
//************************************************************************************//
void Dump::timeseries(const std::vector<double> &series, const std::string &filename, const int &itime)
{

    if (m_mpi->prank == 0)
    {

        // Define filename
        std::string full_filename = "./data/" + filename + ".dat";
        std::ofstream dump_timeseries(full_filename, std::ios_base::app); // append mode

        // Write to file: first the time step
        dump_timeseries << itime << " ";

        // Then the data
        for (int i=0; i<series.size(); i++)
        {
            dump_timeseries << series[i] << " ";
        }

        // End the line
        dump_timeseries << std::endl;

        // Close the file
        dump_timeseries.close();

    }

}

//************************************************************************************//
// Write the grid to disk
//************************************************************************************//
void Dump::grid(ZeltronArray1D<double> &xgrid, const std::string &filename, int SUB, bool ghost)
{

    if (m_mpi->prank == 0)
    {

        // Copy on the host
        auto m_xgrid_dump = ZeltronHostArray1D<double>("xgrid_dump", xgrid.extent(0));
        Kokkos::deep_copy(m_xgrid_dump, xgrid);

        // Full filename
        auto full_filename = "data/" + filename + ".dat";

        // Write to disk
        std::ofstream dump_grid(full_filename);

        for (int i=0+ghost; i< xgrid.extent(0)-2*ghost; i+=SUB)
        {
            dump_grid << m_xgrid_dump(i) << std::endl;
        }

    }

}

//************************************************************************************//
// Dump a 1D array to disk (e.g., the particle spectrum)
//************************************************************************************//
void Dump::spectrum(ZeltronArray1D<double> &spectrum, const std::string &filename, const int &itime)
{

    // Full domain spectrum
    auto spectrum_global = ZeltronArray1D<double>("spectrum_global", spectrum.extent(0));

    #ifdef WITH_MPI
    // MPI reduction
    MPI_Reduce(spectrum.data(), spectrum_global.data(), spectrum.extent(0), MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    #else
    Kokkos::deep_copy(spectrum_global, spectrum);
    #endif

    // Write the spectrum to disk
    if (m_mpi->prank == 0)
    {
        // Copy on the host
        auto m_spectrum_dump = ZeltronHostArray1D<double>("spectrum_dump", spectrum_global.extent(0));
        Kokkos::deep_copy(m_spectrum_dump, spectrum_global);

        // Full filename
        auto full_filename = "data/" + filename + std::to_string(itime) + ".dat";

        // Write to disk
        std::ofstream dump_spectrum(full_filename);

        for (int i=0; i< spectrum_global.extent(0); i++)
        {
            dump_spectrum << m_spectrum_dump(i) << std::endl;
        }
    }

}

//************************************************************************************//
// Dumping a grid field to disk or checkpointing/restoring a field component
//************************************************************************************//

// Parallel writing to disk of a subsampled 3D field defined on the simulation grid (e.g., fields, currents, etc.)
// or CHECKPOINTING the raw field data, including the ghost cells: set "checkpoint == true"
void Dump::field(ZeltronArray3D<double> &field, const std::string &filename, const int &itime, bool checkpoint)
{

    // Copy the parameters on the device
    auto dparams = params;

    // Simulation dimension
    int dim = m_mpi->dim;

    // Declare variables
    std::string full_filename;
    int local_NX, local_NY, local_NZ, global_NX, global_NY, global_NZ;
    ZeltronHostArray3D<double> field_host;
    
    // Regular data dump with subsampling factor and the without ghost cells
    if (checkpoint == false)
    {
        // Full filename
        full_filename = "data/" + filename + std::to_string(itime) + ".zpp";

        // Subsampled sizes of the 3D field per MPI domain to write to disk without the ghost cells
        local_NX = (m_mpi->NCXp) / params.SUBX;
        local_NY = (dim > 1) ? (m_mpi->NCYp) / params.SUBY : 1;
        local_NZ = (dim > 2) ? (m_mpi->NCZp) / params.SUBZ : 1;

        // Global subsampled sizes of the 3D field
        global_NX = dparams.NCX / dparams.SUBX;
        global_NY = (dim > 1) ? dparams.NCY / dparams.SUBY : 1;
        global_NZ = (dim > 2) ? dparams.NCZ / dparams.SUBZ : 1;

        // Create an Zeltron array without the ghost cell
        auto field_no_ghosts = ZeltronArray3D<double>("field_no_ghosts", local_NX, local_NY, local_NZ);

        zeltron_for("fill_no_ghosts", 0, local_NX, 0, local_NY, 0, local_NZ, KOKKOS_LAMBDA(int i, int j, int k) {
            if (dim == 1)
                field_no_ghosts(i,j,k) = field( (i*dparams.SUBX) + 1, j, k);
            else if (dim == 2)
                field_no_ghosts(i,j,k) = field( (i*dparams.SUBX) + 1, (j*dparams.SUBY) + 1, k);
            else if (dim == 3)
                field_no_ghosts(i,j,k) = field( (i*dparams.SUBX) + 1, (j*dparams.SUBY) + 1, (k*dparams.SUBZ) + 1);
        });

        // Copy the array data per MPI process from the device to the host for writing to disk
        field_host = ZeltronHostArray3D<double>("field_host", local_NX, local_NY, local_NZ);
        Kokkos::deep_copy(field_host, field_no_ghosts);
    }
    else // Checkpointing the raw field data, including the ghost cells
    {
        // Full filename
        full_filename = "checkpoints/" + filename + std::to_string(itime) + ".zpp";

        // Sizes of the 3D field per MPI domain to write to disk with the ghost cells
        local_NX = m_mpi->size_x;
        local_NY = m_mpi->size_y;
        local_NZ = m_mpi->size_z;

        // Global size of the 3D field
        global_NX = local_NX * dparams.NPX;
        global_NY = local_NY * dparams.NPY;
        global_NZ = local_NZ * dparams.NPZ;

        // Copy the array data per MPI process from the device to the host for writing to disk
        field_host = ZeltronHostArray3D<double>("field_host", local_NX, local_NY, local_NZ);
        Kokkos::deep_copy(field_host, field);
    }

    //--------------------------------------------------------------
    // Parallel writing to disk using MPI-IO
    //--------------------------------------------------------------
    #ifdef WITH_MPI

        // Open the file in writing mode
        MPI_File file;
        MPI_File_open(MPI_COMM_WORLD, full_filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &file);

        // Declare the relevant quantities for MPI_Type_create_subarray
        int global_size[3] = {global_NX, global_NY, global_NZ};
        int subsize[3]     = {local_NX, local_NY, local_NZ};
        int offset[3]      = {(m_mpi->coords[0]) * local_NX, (m_mpi->coords[1]) * local_NY, (m_mpi->coords[2]) * local_NZ};

        // Create data type per MPI subdomain
        MPI_Datatype filetype;
        MPI_Type_create_subarray(3, global_size, subsize, offset, MPI_ORDER_C, MPI_DOUBLE, &filetype);
        MPI_Type_commit(&filetype);

        // Define the view of the file for each MPI process
        MPI_File_set_view(file, 0, MPI_DOUBLE, filetype, "native", MPI_INFO_NULL);

        // Write each subdomain to disk using MPI-IO
        MPI_File_write_all(file, field_host.data(), local_NX * local_NY * local_NZ, MPI_DOUBLE, MPI_STATUS_IGNORE);

        // Close the file
        MPI_File_close(&file);

    #else

    //--------------------------------------------------------------
    // If no MPI serial writing to disk
    //--------------------------------------------------------------
        
        // Open the file in binary mode
        std::ofstream dump_field(full_filename, std::ios::binary);
        
        // Write the field data in binary format
        dump_field.write(reinterpret_cast<const char*>(field_host.data()), global_NX * global_NY * global_NZ * sizeof(double));

        // Close the file
        dump_field.close();

    #endif

}

//************************************************************************************//
// RESTORE a field component from checkpoint data
//************************************************************************************//
void Dump::restore_field(ZeltronArray3D<double> &field, const std::string &filename, const int &itime)
{

    std::string full_filename = "checkpoints/" + filename + std::to_string(itime) + ".zpp";

    // Define the local and global sizes of the field to read
    int local_NX = m_mpi->size_x;
    int local_NY = m_mpi->size_y;
    int local_NZ = m_mpi->size_z;

    // Will retrieve the data on the host first
    auto field_host = ZeltronHostArray3D<double>("field_host", local_NX, local_NY, local_NZ);

    //--------------------------------------------------------------
    // Parallel reading from disk using MPI-IO
    //--------------------------------------------------------------

    #ifdef WITH_MPI

        MPI_File file;
        MPI_File_open(MPI_COMM_WORLD, full_filename.c_str(), MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

        // Compute the global size of the field
        int global_NX = local_NX * params.NPX;
        int global_NY = local_NY * params.NPY;
        int global_NZ = local_NZ * params.NPZ;

        int global_size[3] = {global_NX, global_NY, global_NZ};
        int subsize[3] = {local_NX, local_NY, local_NZ};
        int offset[3] = {(m_mpi->coords[0]) * local_NX, (m_mpi->coords[1]) * local_NY, (m_mpi->coords[2]) * local_NZ};

        MPI_Datatype filetype;
        MPI_Type_create_subarray(3, global_size, subsize, offset, MPI_ORDER_C, MPI_DOUBLE, &filetype);
        MPI_Type_commit(&filetype);

        MPI_File_set_view(file, 0, MPI_DOUBLE, filetype, "native", MPI_INFO_NULL);

        // Read the field data in parallel
        MPI_File_read_all(file, field_host.data(), local_NX * local_NY * local_NZ, MPI_DOUBLE, MPI_STATUS_IGNORE);

        MPI_File_close(&file);

        // Copy data from host to device
        Kokkos::deep_copy(field, field_host);

    #else // Serial execution

        std::ifstream dump_field(full_filename, std::ios::binary);
        dump_field.read(reinterpret_cast<char*>(field_host.data()), local_NX * local_NY * local_NZ * sizeof(double));
        dump_field.close();

        Kokkos::deep_copy(field, field_host);

    #endif

}

//************************************************************************************//
// Dumping/checkpointing/restoring the particles to disk
//************************************************************************************//

// Parallel DUMPING of a subsample of the particles to disk
// or CHECKPOINTING the raw particle data, without the safety factor, set: "checkpoint == true"
void Dump::particles(ZeltronParticleArray<double> &particles, const int NP, const std::string &filename, const int &itime, bool checkpoint)
{
    
    // Copy the parameters on the device
    auto dparams = params;

    // Declare variables
    std::string full_filename;
    int local_NP;
    ZeltronHostArray2D<double> particles_host;

    // Regular data dump with subsampling factor and the without safety factor
    if (checkpoint == false)
    {

        // Full filename
        full_filename = "data/" + filename + std::to_string(itime) + ".zpp";

        // Size of the particles array
        local_NP = int(NP / params.SUB_PARTICLES);

        // Create a Zeltron array for the subsampled particles and without the safety factor
        auto particles_sub = ZeltronArray2D<double>("particles_sub", local_NP, 8);

        zeltron_for("fill_particles_sub", 0, local_NP, 0, 8, KOKKOS_LAMBDA(int i, int j) {
            particles_sub(i,j) = particles(i*dparams.SUB_PARTICLES, j);
        });

        // Copy the array data per MPI process from the device to the host for writing to disk
        particles_host = ZeltronHostArray2D<double>("particles_host", local_NP, 8);
        Kokkos::deep_copy(particles_host, particles_sub);

    }

    else // Checkpointing the raw particle data (without the safety factor)

    {
        // Full filename
        full_filename = "checkpoints/" + filename + std::to_string(itime) + ".zpp";

        // Size of the particles array without the safety factor
        local_NP = NP;

        // Create a Zeltron array for all the particles and without the safety factor
        auto particles_sub = ZeltronArray2D<double>("particles_all", local_NP, 8);

        zeltron_for("fill_particles_all", 0, local_NP, 0, 8, KOKKOS_LAMBDA(int i, int j) {
            particles_sub(i,j) = particles(i, j);
        });

        // Copy the array data per MPI process from the device to the host for writing to disk
        particles_host = ZeltronHostArray2D<double>("particles_host", local_NP, 8);
        Kokkos::deep_copy(particles_host, particles_sub);

    }

    //--------------------------------------------------------------
    // Parallel writing to disk using MPI-IO
    //--------------------------------------------------------------
    #ifdef WITH_MPI

        MPI_Offset header_size = 0;

        // If checkpointing, write a header with the number of particles per process
        if (checkpoint)
        {
            // Gather the number of particles per process
            std::vector<int> NP_per_process(m_mpi->psize, 0);
            MPI_Gather(&local_NP, 1, MPI_INT, NP_per_process.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
            
            if (m_mpi->prank == 0) 
            {
                // Write the hearder
                std::ofstream header_file(full_filename, std::ios::binary);
                header_file.write(reinterpret_cast<const char*>(NP_per_process.data()), m_mpi->psize * sizeof(int));
                header_file.close();
            }

            // Compute the header size
            header_size = m_mpi->psize * sizeof(int);

        }

        // Computation of the offset for each MPI process
        int offset = 0;

        // MPI parallel reduction to compute the offset
        MPI_Exscan(&local_NP, &offset, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

        // Open the file in writing mode
        MPI_File file;
        MPI_File_open(MPI_COMM_WORLD, full_filename.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY, MPI_INFO_NULL, &file);

        // Each process writes its data at the correct offset
        MPI_Offset file_offset = header_size + static_cast<MPI_Offset>(offset) * 8 * sizeof(double);

        // Write the particle data in parallel
        MPI_File_write_at(file, file_offset, particles_host.data(), local_NP * 8, MPI_DOUBLE, MPI_STATUS_IGNORE);

        // Close the file
        MPI_File_close(&file);

    #else

    //--------------------------------------------------------------
    // If no MPI serial writing to disk
    //--------------------------------------------------------------

        // Open the file in binary mode
        std::ofstream dump_particles(full_filename, std::ios::binary);

    if (checkpoint)
    {
        // Write a header with the total number of particles
        dump_particles.write(reinterpret_cast<const char*>(&local_NP), sizeof(int));
    }

        // Write the particle data in binary format
        dump_particles.write(reinterpret_cast<const char*>(particles_host.data()), local_NP * 8 * sizeof(double));

        // Close the file
        dump_particles.close();

    #endif

}

//************************************************************************************//
// RESTORE particles from checkpoint data
//************************************************************************************//
void Dump::restore_particles(ZeltronParticleArray<double> &particles, int &local_NP, const std::string &filename, const int &itime)
{

    std::string full_filename = "checkpoints/" + filename + std::to_string(itime) + ".zpp";
    
    // Read first the header to get the number of particles per process
    std::vector<int> NP_per_process(m_mpi->psize, 0);

    if (m_mpi->prank == 0)
    {
        std::ifstream header_file(full_filename, std::ios::binary);
        header_file.read(reinterpret_cast<char*>(NP_per_process.data()), m_mpi->psize * sizeof(int));
        header_file.close();
    }
    
    #ifdef WITH_MPI
    MPI_Bcast(NP_per_process.data(), m_mpi->psize, MPI_INT, 0, MPI_COMM_WORLD);
    #endif

    // Number of particle per MPI process to read (without the safety factor)
    local_NP = NP_per_process[m_mpi->prank];
    
    // Will retrieve the data on the host first
    auto particles_host = ZeltronHostArray2D<double>("particles_host", local_NP, 8);

    // Temporary device array containing all the particles with the same layout as the host (Right)
    auto particles_temp = ZeltronArray2D<double>("particles_device", local_NP, 8);

    // Resize and initialize the particles array
    Kokkos::resize(particles, local_NP, 8);

    #ifdef WITH_MPI

        MPI_Offset header_size = m_mpi->psize * sizeof(int);

        // Compute the offset for each MPI process
        int offset = 0;
        MPI_Exscan(&local_NP, &offset, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

        MPI_File file;
        MPI_File_open(MPI_COMM_WORLD, full_filename.c_str(), MPI_MODE_RDONLY, MPI_INFO_NULL, &file);

        MPI_Offset file_offset = header_size + static_cast<MPI_Offset>(offset) * 8 * sizeof(double);

        // Parallel reading
        MPI_File_read_at(file, file_offset, particles_host.data(), local_NP * 8, MPI_DOUBLE, MPI_STATUS_IGNORE);

        MPI_File_close(&file);

    #else // Serial execution

        std::ifstream dump_particles(full_filename, std::ios::binary);

        // Read (again) the number of particles just to increment the file pointer
        dump_particles.read(reinterpret_cast<char*>(&local_NP), sizeof(int));

        // Read the particle data
        dump_particles.read(reinterpret_cast<char*>(particles_host.data()), local_NP * 8 * sizeof(double));

        // Close the file
        dump_particles.close();

    #endif

    // Copy from the host to the device
    Kokkos::deep_copy(particles_temp, particles_host);

    // Reorder the data from the host layout (Right) to the device layout (Left)
    zeltron_for("reorder_particles", 0, local_NP, 0, 8, KOKKOS_LAMBDA(int i, int j) {
        particles(i,j) = particles_temp(i,j);
    });

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Dump::~Dump()
{

}