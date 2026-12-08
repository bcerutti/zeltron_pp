//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "outputs/analysis.hpp"
#include "particles/particles.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Analysis::Analysis(const Grid *mygrid, Mpi *mpi, Dump *dump, const Fields *myfields) : m_grid(mygrid), m_mpi(mpi), m_dump(dump), m_fields(myfields)
{

    // Allocate the normalized 4-velocity array
    this->m_ugrid = ZeltronArray1D<double>("ugrid", params.NU + 1);

}

//************************************************************************************//
// Check whether arrays are allocated and if not allocate
//************************************************************************************//
void Analysis::check_allocation(const ParticleDiagnostics &diagnostics)
{

    // Allocate the particle spectrum per MPI process
    if (diagnostics.spectrum && this->m_spectrum.data() == nullptr) {
        this->m_spectrum = ZeltronArray1D<double>("spectrum", params.NU + 1);
    }

    // Allocate the particle number density per MPI process
    if (diagnostics.density && this->m_density.data() == nullptr) {
        this->m_density = ZeltronArray3D<double>("density", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

    // Allocate the particle fluxes and energy density per MPI process
    if (diagnostics.flux && this->energy_density.data() == nullptr) {
        this->energy_density = ZeltronArray3D<double>("energy_density", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Part_Flux_X    = ZeltronArray3D<double>("Part_Flux_X"   , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Part_Flux_Y    = ZeltronArray3D<double>("Part_Flux_Y"   , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Part_Flux_Z    = ZeltronArray3D<double>("Part_Flux_Z"   , m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

    // Allocate the stress-energy tensor per MPI process
    if (diagnostics.pressure && this->Pressure_xx.data() == nullptr) {
        this->Pressure_xx = ZeltronArray3D<double>("Pressure_xx", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Pressure_xy = ZeltronArray3D<double>("Pressure_xy", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Pressure_xz = ZeltronArray3D<double>("Pressure_xz", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Pressure_yy = ZeltronArray3D<double>("Pressure_yy", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Pressure_yz = ZeltronArray3D<double>("Pressure_yz", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
        this->Pressure_zz = ZeltronArray3D<double>("Pressure_zz", m_mpi->size_x, m_mpi->size_y, m_mpi->size_z);
    }

}

//************************************************************************************//
// Generate the normalized 4-velocity array (log-spaced)
//************************************************************************************//
void Analysis::generate_ugrid()
{

    // Copy the parameters on the device
    auto dparams = params;

    auto ugrid = this->m_ugrid;

    // Generate the normalized 4-velocity array (log-spaced)
    zeltron_for("generate_ugrid", 0, params.NU + 1, KOKKOS_LAMBDA(int i) {
        ugrid(i) = std::pow(10.0, std::log10(dparams.upmin)+i*(std::log10(dparams.upmax)-std::log10(dparams.upmin))/dparams.NU);
    });

    // Dump to disk
    m_dump->grid(ugrid, "u");

}

//************************************************************************************//
// Computes and dump the total EM energy
//************************************************************************************//
void Analysis::EM_energy(const int &itime)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Simulation dimension
    int dim = m_mpi->dim;

    // Calling the fields
    auto m_Ex = this->m_fields->m_Ex;
    auto m_Ey = this->m_fields->m_Ey;
    auto m_Ez = this->m_fields->m_Ez;
    auto m_Bx = this->m_fields->m_Bx;
    auto m_By = this->m_fields->m_By;
    auto m_Bz = this->m_fields->m_Bz;

    // Number of cells
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;

    // Calling the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;

    // Initialize the total EM energy per MPI domain
    double Energy_Magnetic = 0.0;
    double Energy_Electric = 0.0;

    // Compute the total EM energy per MPI domain: Eem = Sum_cells { 1/8pi * (E^2 + B^2) dV_cell }
    zeltron_reduce("compute_Bfield_energy", 1, NCXp+1, 1, NCYp+1, 1, NCZp+1, KOKKOS_LAMBDA(int i, int j, int k, double &local_Energy_Magnetic) {        
        double dV = Metric::cell_volume(coordinates, xgp(i), xgp(i+1), ygp(j), ygp(j+1), zgp(k), zgp(k+1), dim); // Cell volume
        local_Energy_Magnetic += (m_Bx(i,j,k)*m_Bx(i,j,k) + m_By(i,j,k)*m_By(i,j,k) + m_Bz(i,j,k)*m_Bz(i,j,k)) * dV / (8.0 * pi);
    }, Kokkos::Sum<double> (Energy_Magnetic));

    zeltron_reduce("compute_Efield_energy", 1, NCXp+1, 1, NCYp+1, 1, NCZp+1, KOKKOS_LAMBDA(int i, int j, int k, double &local_Energy_Electric) {
        double dV = Metric::cell_volume(coordinates, xgp(i), xgp(i+1), ygp(j), ygp(j+1), zgp(k), zgp(k+1), dim); // Cell volume
        local_Energy_Electric += (m_Ex(i,j,k)*m_Ex(i,j,k) + m_Ey(i,j,k)*m_Ey(i,j,k) + m_Ez(i,j,k)*m_Ez(i,j,k)) * dV / (8.0 * pi);
    }, Kokkos::Sum<double> (Energy_Electric));

    #ifdef WITH_MPI
    // Full domain EM energy
    double Energy_Magnetic_global = 0.0;
    double Energy_Electric_global = 0.0;

    // MPI reduction
    MPI_Reduce(&Energy_Magnetic, &Energy_Magnetic_global, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&Energy_Electric, &Energy_Electric_global, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    
    #else
    double Energy_Magnetic_global = Energy_Magnetic;
    double Energy_Electric_global = Energy_Electric;
    #endif

    // Write the EM energy to disk
    if (m_mpi->prank == 0)
    {
        m_dump->timeseries({Energy_Magnetic_global, Energy_Electric_global}, "EM_energy", itime);
    }

}

//************************************************************************************//
// Computes and dump the total particle kinetic energy
//************************************************************************************//
void Analysis::kinetic_energy(const Particles *my_particles, const std::string &species, const int &itime)
{

    // Calling the particles
    auto particles = my_particles->m_particles;

    // Number of particles
    int m_NP = my_particles->m_NP;

    // Initialize the total kinetic energy
    double Ekinetic = 0.0;

    // Compute the total kinetic energy: Ekin = sum_i gamma_i m_i c^2
    zeltron_reduce("compute_kinetic_energy", 0, m_NP, KOKKOS_LAMBDA(int i, double &local_Ekinetic) {
        local_Ekinetic += particles(i,6) * Kokkos::sqrt(1.0 + particles(i,3)*particles(i,3) + particles(i,4)*particles(i,4) + particles(i,5)*particles(i,5)) * me * c * c;
    }, Kokkos::Sum<double> (Ekinetic));

    #ifdef WITH_MPI
    // Full domain kinetic energy
    double Ekinetic_global = 0.0;

    // MPI reduction
    MPI_Reduce(&Ekinetic, &Ekinetic_global, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);

    #else
    double Ekinetic_global = Ekinetic;
    #endif

    // Write the kinetic energy to disk
    if (m_mpi->prank == 0)
    {
        m_dump->timeseries({Ekinetic_global}, "Ekin_" + species, itime);
    }

}

//************************************************************************************//
// Analyse the particle distribution function:
// - Compute the particle spectrum
// - Compute the particle number density
// - Compute the particle fluxes and energy density
// - Compute the pressure tensor
//************************************************************************************//
void Analysis::particles(const Particles *my_particles, const ParticleDiagnostics &diagnostics, const std::string &species, const int &itime, const bool dump)
{

    // Check array allocation
    this->check_allocation(diagnostics);

    // Copy the parameters on the device
    auto dparams = params;

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(dparams.coordinates);

    // Get grid types
    auto grid_type_x = Spacing::get_grid_type(dparams.grid_x);
    auto grid_type_y = Spacing::get_grid_type(dparams.grid_y);
    auto grid_type_z = Spacing::get_grid_type(dparams.grid_z);

    // Calling the particles
    auto particles = my_particles->m_particles;

    // Number of particles
    auto m_NP = my_particles->m_NP;

    // Particle mass
    auto mass = my_particles->m_mass;

    // Simulation dimension
    auto dim = m_mpi->dim;

    // Load the analysis arrays
    auto m_ugrid        = this->m_ugrid;
    auto m_spectrum     = this->m_spectrum;
    auto m_density      = this->m_density;
    auto energy_density = this->energy_density;
    auto Part_Flux_X    = this->Part_Flux_X;
    auto Part_Flux_Y    = this->Part_Flux_Y;
    auto Part_Flux_Z    = this->Part_Flux_Z;
    auto Pressure_xx    = this->Pressure_xx;
    auto Pressure_xy    = this->Pressure_xy;
    auto Pressure_xz    = this->Pressure_xz;
    auto Pressure_yy    = this->Pressure_yy;
    auto Pressure_yz    = this->Pressure_yz;
    auto Pressure_zz    = this->Pressure_zz;

    if (diagnostics.spectrum) {
        // Initialize
        Kokkos::deep_copy(m_spectrum, 0.0);
    }

    if (diagnostics.density) {
        // Initialize
        Kokkos::deep_copy(m_density, 0.0);
    }

    if (diagnostics.flux) {
        // Initialize
        Kokkos::deep_copy(energy_density, 0.0);
        Kokkos::deep_copy(Part_Flux_X   , 0.0);
        Kokkos::deep_copy(Part_Flux_Y   , 0.0);
        Kokkos::deep_copy(Part_Flux_Z   , 0.0);
    }

    // Stress-energy tensor: density * 4-velocity * 4-velocity
    if (diagnostics.pressure) {
        // Initialize
        Kokkos::deep_copy(Pressure_xx, 0.0);
        Kokkos::deep_copy(Pressure_xy, 0.0);
        Kokkos::deep_copy(Pressure_xz, 0.0);
        Kokkos::deep_copy(Pressure_yy, 0.0);
        Kokkos::deep_copy(Pressure_yz, 0.0);
        Kokkos::deep_copy(Pressure_zz, 0.0);
    }

    // Load the local grid
    auto xgp = m_grid->xgp;
    auto ygp = m_grid->ygp;
    auto zgp = m_grid->zgp;

    // Load the grid spacing
    auto dx = m_grid->get_dx();
    auto dy = m_grid->get_dy();
    auto dz = m_grid->get_dz();

    // Loop over all the particles
    zeltron_for("analyse_particles", 0, m_NP, KOKKOS_LAMBDA(int ip) {

        // Extract the particle position and momentum
        double xpart = particles(ip,0);
        double ypart = particles(ip,1);
        double zpart = particles(ip,2);
        double ux    = particles(ip,3);
        double uy    = particles(ip,4);
        double uz    = particles(ip,5);
        double wght  = particles(ip,6);

        // Compute the 4-velocity and Lorentz factor
        double up = Kokkos::sqrt(ux*ux + uy*uy + uz*uz);
        double gamma = Kokkos::sqrt(1. + up*up);

        // ------------------------------------------------------------------//
        // 1. Compute the particle spectrum
        // ------------------------------------------------------------------//
        if (diagnostics.spectrum) {
            // Get the particle velocity bin
            // But check first if the particle is in the 4-velocity range
            bool in_range = (up >= dparams.upmin) && (up <= dparams.upmax);
            int iu = in_range * int((std::log10(up) - std::log10(dparams.upmin)) / ((std::log10(dparams.upmax) - std::log10(dparams.upmin))/dparams.NU));
            
            // Compute the particle spectrum
            Kokkos::atomic_add(&m_spectrum(iu), in_range * wght / (m_ugrid(iu+1) - m_ugrid(iu)));
        }

        // ------------------------------------------------------------------//
        // 2. Compute the particle number density
        // ------------------------------------------------------------------//

        int ix, iy, iz;
        double dV;

        if (diagnostics.density || diagnostics.flux || diagnostics.pressure) {

            // Get the cell indices from the particle position
            ix =             Spacing::get_cell_index(xpart, xgp(0), dx, grid_type_x);
            iy = (dim > 1) ? Spacing::get_cell_index(ypart, ygp(0), dy, grid_type_y) : 0;
            iz = (dim > 2) ? Spacing::get_cell_index(zpart, zgp(0), dz, grid_type_z) : 0;

            // Compute the cell volume
            dV = Metric::cell_volume(coordinates, xgp(ix), xgp(ix+1), ygp(iy), ygp(iy+1), zgp(iz), zgp(iz+1), dim);

            // Compute the particle number density
            Kokkos::atomic_add(&m_density(ix, iy, iz), wght / dV);
        }

        // ------------------------------------------------------------------//
        // 3. Compute the particle fluxes
        // ------------------------------------------------------------------//
        if (diagnostics.flux) {
            Kokkos::atomic_add(&energy_density(ix, iy, iz), (wght * gamma * mass * c * c) / dV);
            Kokkos::atomic_add(&Part_Flux_X(ix, iy, iz), (wght * c * ux / gamma) / dV);
            Kokkos::atomic_add(&Part_Flux_Y(ix, iy, iz), (wght * c * uy / gamma) / dV);
            Kokkos::atomic_add(&Part_Flux_Z(ix, iy, iz), (wght * c * uz / gamma) / dV);
        }

        // ------------------------------------------------------------------//
        // 4. Compute the pressure tensor
        // ------------------------------------------------------------------//
        if (diagnostics.pressure) {
            Kokkos::atomic_add(&Pressure_xx(ix, iy, iz), (wght * mass * c * c * ux * ux / gamma) / dV);
            Kokkos::atomic_add(&Pressure_xy(ix, iy, iz), (wght * mass * c * c * ux * uy / gamma) / dV);
            Kokkos::atomic_add(&Pressure_xz(ix, iy, iz), (wght * mass * c * c * ux * uz / gamma) / dV);
            Kokkos::atomic_add(&Pressure_yy(ix, iy, iz), (wght * mass * c * c * uy * uy / gamma) / dV);
            Kokkos::atomic_add(&Pressure_yz(ix, iy, iz), (wght * mass * c * c * uy * uz / gamma) / dV);
            Kokkos::atomic_add(&Pressure_zz(ix, iy, iz), (wght * mass * c * c * uz * uz / gamma) / dV);
        }

    });

    // Dump data to disk
    if (diagnostics.spectrum && dump == true) {
        m_dump->spectrum(m_spectrum, "spectra/spectrum_" + species, itime);
    }

    if (diagnostics.density && dump == true) {
        m_dump->field(m_density, "densities/density_" + species, itime);
    }

    if (diagnostics.flux && dump == true) {
        m_dump->field(energy_density, "fluxes/energy_density_" + species, itime);
        m_dump->field(Part_Flux_X   , "fluxes/flux_X_" + species, itime);
        m_dump->field(Part_Flux_Y   , "fluxes/flux_Y_" + species, itime);
        m_dump->field(Part_Flux_Z   , "fluxes/flux_Z_" + species, itime);
    }

    if (diagnostics.pressure && dump == true) {
        m_dump->field(Pressure_xx, "pressures/Pressure_xx_" + species, itime);
        m_dump->field(Pressure_xy, "pressures/Pressure_xy_" + species, itime);
        m_dump->field(Pressure_xz, "pressures/Pressure_xz_" + species, itime);
        m_dump->field(Pressure_yy, "pressures/Pressure_yy_" + species, itime);
        m_dump->field(Pressure_yz, "pressures/Pressure_yz_" + species, itime);
        m_dump->field(Pressure_zz, "pressures/Pressure_zz_" + species, itime);
    }

}

//************************************************************************************//
// Analyse the particle distribution function measured by FIDO in GRPIC:
// - Compute the particle spectrum
// - Compute the particle number density
//************************************************************************************//
void Analysis::particles_GR(const Particles *my_particles, const ParticleDiagnostics &diagnostics, const std::string &species, const int &itime, const bool dump)
{

    // Check array allocation
    this->check_allocation(diagnostics);

    // Copy the parameters on the device
    auto dparams = params;

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(dparams.coordinates);

    // Get grid types
    auto grid_type_x = Spacing::get_grid_type(dparams.grid_x);
    auto grid_type_y = Spacing::get_grid_type(dparams.grid_y);
    auto grid_type_z = Spacing::get_grid_type(dparams.grid_z);

    // Calling the particles
    auto particles = my_particles->m_particles;

    // Number of particles
    auto m_NP = my_particles->m_NP;

    // Particle mass
    //auto mass = my_particles->m_mass;

    // Black hole spin
    auto spin = dparams.spin;

    // Simulation dimension
    auto dim = m_mpi->dim;

    // Load the analysis arrays
    auto m_ugrid        = this->m_ugrid;
    auto m_spectrum     = this->m_spectrum;
    auto m_density      = this->m_density;

    if (diagnostics.spectrum) {
        // Initialize
        Kokkos::deep_copy(m_spectrum, 0.0);
    }

    if (diagnostics.density) {
        // Initialize
        Kokkos::deep_copy(m_density, 0.0);
    }

    // Load the local grid
    auto xgp = m_grid->xgp;
    auto ygp = m_grid->ygp;
    auto zgp = m_grid->zgp;

    // Load the grid spacing
    auto dx = m_grid->get_dx();
    auto dy = m_grid->get_dy();
    auto dz = m_grid->get_dz();

    // Loop over all the particles
    zeltron_for("analyse_particles", 0, m_NP, KOKKOS_LAMBDA(int ip) {

        // Extract the particle position and momentum
        double xpart = particles(ip,0);
        double ypart = particles(ip,1);
        double zpart = particles(ip,2);
        double uxd   = particles(ip,3);
        double uyd   = particles(ip,4);
        double uzd   = particles(ip,5);
        double wght  = particles(ip,6);

        // Compute the 4-velocity norm: u = np.sqrt(u_i u^i) and Lorentz factor: gamma = np.sqrt(1 + u_i u^i)
        auto m = Metric::get_metric_elements(coordinates, xpart, ypart, zpart, spin);
        double u2 = m.hxx_inv * uxd * uxd + m.hyy_inv * uyd * uyd + m.hzz_inv * uzd * uzd + 2.0 * m.hxy_inv * uxd * uyd + 2.0 * m.hxz_inv * uxd * uzd + 2.0 * m.hyz_inv * uyd * uzd;
        double up = Kokkos::sqrt(u2);
        double gamma = Kokkos::sqrt(1. + u2);

        // ------------------------------------------------------------------//
        // 1. Compute the particle spectrum
        // ------------------------------------------------------------------//
        if (diagnostics.spectrum) {
            // Get the particle velocity bin
            // But check first if the particle is in the 4-velocity range
            bool in_range = (up >= dparams.upmin) && (up <= dparams.upmax);
            int iu = in_range * int((std::log10(up) - std::log10(dparams.upmin)) / ((std::log10(dparams.upmax) - std::log10(dparams.upmin))/dparams.NU));
            
            // Compute the particle spectrum
            Kokkos::atomic_add(&m_spectrum(iu), in_range * wght / (m_ugrid(iu+1) - m_ugrid(iu)));
        }

        // ------------------------------------------------------------------//
        // 2. Compute the particle number density
        // ------------------------------------------------------------------//

        int ix, iy, iz;
        double dV;

        if (diagnostics.density || diagnostics.flux || diagnostics.pressure) {

            // Get the cell indices from the particle position
            ix =             Spacing::get_cell_index(xpart, xgp(0), dx, grid_type_x);
            iy = (dim > 1) ? Spacing::get_cell_index(ypart, ygp(0), dy, grid_type_y) : 0;
            iz = (dim > 2) ? Spacing::get_cell_index(zpart, zgp(0), dz, grid_type_z) : 0;

            // Compute the cell volume
            dV = Metric::cell_volume(coordinates, xgp(ix), xgp(ix+1), ygp(iy), ygp(iy+1), zgp(iz), zgp(iz+1), dim, spin);

            // Compute the particle number density
            Kokkos::atomic_add(&m_density(ix, iy, iz), wght / dV);
        }

    });

    // Dump data to disk
    if (diagnostics.spectrum && dump == true) {
        m_dump->spectrum(m_spectrum, "spectra/spectrum_" + species, itime);
    }

    if (diagnostics.density && dump == true) {
        m_dump->field(m_density, "densities/density_" + species, itime);
    }

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Analysis::~Analysis()
{

}

