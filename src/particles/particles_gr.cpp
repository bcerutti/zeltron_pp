//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "particles/particles_gr.hpp"
#include "particles/pusher.hpp"
#include "fields/interpolation.hpp"
#include "currents/deposition.hpp"
#include "outputs/tracker.hpp"
#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Particles_gr::Particles_gr(const double mass, const double charge, const Fields *myfields, Currents *mycurrents, const Grid *mygrid, Mpi *mpi, int species_index) : Particles(mass, charge, myfields, mycurrents, mygrid, mpi, species_index)
{

    // The particle array is defined and allocated in the base class as a 2D array with 8 columns:
    // In GRPIC, they correspond to the coordinates x^i and the momenta u_i, the weight and the tag of the particle.

}

//************************************************************************************//
// Update the particle position and momentum, and deposit the currents
//************************************************************************************//
void Particles_gr::GRpush_and_deposit(const int it, ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                                                    ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, Setup *setup)
{

    // Copy the parameters on the device
    auto dparams = params;
    auto xmin    = dparams.xmin;
    auto xmax    = dparams.xmax;
    auto ymin    = dparams.ymin;
    auto ymax    = dparams.ymax;
    auto zmin    = dparams.zmin;
    auto zmax    = dparams.zmax;

    // Get black hole spin
    auto spin = dparams.spin;

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(dparams.coordinates);

    // Get grid types
    auto grid_x = Spacing::get_grid_type(dparams.grid_x);
    auto grid_y = Spacing::get_grid_type(dparams.grid_y);
    auto grid_z = Spacing::get_grid_type(dparams.grid_z);

    // Copy the boundary conditions on the device
    auto bc = setup->bc;

    // Load the damping_strength
    auto damp = dparams.damping_strength;

    // Load the simulation dimension
    auto dim = m_mpi->dim;

    // Calling the time interval, mass, charge
    double m_dt     = this->m_dt;
    double m_mass   = this->m_mass;
    double m_charge = this->m_charge;

    // Calling the particles
    auto m_particles = this->m_particles;

    // Calling the number of particles per MPI process
    int m_NP = this->m_NP;

    // Adjusting the particle buffer size
    if (m_NP > this->m_particles_buffer.extent(0)) {
        Kokkos::resize(this->m_particles_buffer, m_NP, 8);
    }

    // Calling the particle buffer array
    // It serves here to avoid race conditions in updating the particle array in the particle loop
    auto particles_buffer = this->m_particles_buffer;

    // Will count the number of active particles (with non-zero weights)
    auto count_active_particles = this->count_active_particles;
    Kokkos::deep_copy(count_active_particles, 0);

    // Calling the local grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Get cell size
    auto dx = m_grid->get_dx();
    auto dy = m_grid->get_dy();
    auto dz = m_grid->get_dz();

    // Regroup into a single array for interpolation
    double spacing[3] = {dx, dy, dz};

    // Calling the currents
    auto Jx  = this->m_currents->m_Jx;
    auto Jy  = this->m_currents->m_Jy;
    auto Jz  = this->m_currents->m_Jz;
    auto rho = this->m_currents->m_rho;

    #ifdef WITH_MPI
    // Load and initialize the number of particles to SEND to each neighbor
    auto Nparticle_out = this->Nparticle_out;
    Kokkos::deep_copy(Nparticle_out, 0);

    // Load the MPI decomposition dimension
    auto MPI_dim = m_mpi->MPI_dim;

    // Load the number of grid cells per MPI process
    auto NCXp = m_mpi->NCXp;
    auto NCYp = m_mpi->NCYp;
    auto NCZp = m_mpi->NCZp;
    #endif

    // Load the tracked data
    auto tracked_data = this->tracked_data;
    auto tracked_data_time = this->tracked_data_time;

    // define a counter for filling the tracked data
    ZeltronArray1D<int> count_track("count_track", 1);
    
    if (params.track_particles) {
        Kokkos::deep_copy(count_track, 0); // initialize to 0
    }

    // Computation of q*dt/2m*c
    double qdt_over_2mc = m_charge * m_dt / (2.0 * m_mass * c);

    // Normalized radiation-reaction parameter (if enabled)
    // norm_rad_dt = 2/3 ri^2 / (mass * c) * dt, where ri is the classical radius of the particle
    // where ri = re * (me/mass) * (charge/e)^2
    // and 2/3 re^2 = e / (gamma_rad^2 * B0)
    double norm_rad_dt = 0.0;
    if (params.gamma_rad != 0.0) { // i.e., radiation reaction ENABLED
        norm_rad_dt = e / (m_mass * c) * std::pow(me / m_mass, 2.) * std::pow(m_charge / e, 4.) / (params.gamma_rad * params.gamma_rad * setup->B0) * m_dt;
    }
    
    //--------------------------------------------------------------------------------//
    // Loop over all particles
    //--------------------------------------------------------------------------------//
    zeltron_for("GRpush_All", 0, m_NP, KOKKOS_LAMBDA(int i) {

        // Regroup the particle position and momentum into a local array
        double particle[8];

        // Saving the particle position and momentum at time t^n+1/2 for the current deposition
        double particle_t1[8];

        // Fill the particle arrays
        for (int j = 0; j < 8; ++j) {
            particle[j]    = m_particles(i, j);
            particle_t1[j] = m_particles(i, j);
        }

        //--------------------------------------------------------------------------------//
        // Step 1: Interpolate the fields at the particle position
        double Dxp = Interpolation::linear(Dx, particle, xyeep, ygp  , zgp  , spacing, grid_x, grid_y, grid_z, dim);
        double Dyp = Interpolation::linear(Dy, particle, xgp  , yyeep, zgp  , spacing, grid_x, grid_y, grid_z, dim);
        double Dzp = Interpolation::linear(Dz, particle, xgp  , ygp  , zyeep, spacing, grid_x, grid_y, grid_z, dim);
        double Bxp = Interpolation::linear(Bx, particle, xgp  , yyeep, zyeep, spacing, grid_x, grid_y, grid_z, dim);
        double Byp = Interpolation::linear(By, particle, xyeep, ygp  , zyeep, spacing, grid_x, grid_y, grid_z, dim);
        double Bzp = Interpolation::linear(Bz, particle, xyeep, yyeep, zgp  , spacing, grid_x, grid_y, grid_z, dim);

        // Keep a copy before remapping to coordinate-based components for the tracker (if applicable)
        double fields_for_tracker[6] = {Dxp, Dyp, Dzp, Bxp, Byp, Bzp};

        //--------------------------------------------------------------------------------//
        // Step 2: Remap the fields and the particle momentum on the coordinate-based components using the tetrad

        Metric::contravariant_to_coordinates(particle[0], particle[1], particle[2], Dxp, Dyp, Dzp, spin, coordinates);
        Metric::contravariant_to_coordinates(particle[0], particle[1], particle[2], Bxp, Byp, Bzp, spin, coordinates);

        Metric::covariant_to_coordinates(particle[0]   , particle[1]   , particle[2]   , particle[3]   , particle[4]   , particle[5]   , spin, coordinates);
        Metric::covariant_to_coordinates(particle_t1[0], particle_t1[1], particle_t1[2], particle_t1[3], particle_t1[4], particle_t1[5], spin, coordinates);

        // Regroup the fields remapped on the coordinate-based components into a local array for the Boris pusher
        double fields_at_particle[6] = {Dxp, Dyp, Dzp, Bxp, Byp, Bzp};

        //--------------------------------------------------------------------------------//
        // Step 3: Apply half the EM pusher

        // Compute alpha at the particle position
        double alpha = Metric::get_metric_elements(coordinates, particle[0], particle[1], particle[2], spin).alpha;

        // Update the momentum: u_EM^{n} -> u_EM^{n+1/2}
        Pusher::boris(particle, fields_at_particle, 0.5 * alpha * qdt_over_2mc);

        // Apply the radiation-reaction force (if enabled)
        Pusher::radiation_reaction(particle, particle_t1, fields_at_particle, 0.5 * norm_rad_dt);

        // Remap the particle momentum back to covariant components
        Metric::coordinates_to_covariant(particle[0]   , particle[1]   , particle[2]   , particle[3]   , particle[4]   , particle[5]   , spin, coordinates);
        Metric::coordinates_to_covariant(particle_t1[0], particle_t1[1], particle_t1[2], particle_t1[3], particle_t1[4], particle_t1[5], spin, coordinates);

        //--------------------------------------------------------------------------------//
        // Step 4: Apply the full coordinate pusher: x^{n+1/2} -> x^{n+3/2} and the metric-induced force operator
        Pusher::coordinate_push(particle, spin, m_dt, dim, coordinates);

        //--------------------------------------------------------------------------------//
        // Step 5: Apply another half of the EM pusher

        // Interpolate the fields at the new particle position
        Dxp = Interpolation::linear(Dx, particle, xyeep, ygp  , zgp  , spacing, grid_x, grid_y, grid_z, dim);
        Dyp = Interpolation::linear(Dy, particle, xgp  , yyeep, zgp  , spacing, grid_x, grid_y, grid_z, dim);
        Dzp = Interpolation::linear(Dz, particle, xgp  , ygp  , zyeep, spacing, grid_x, grid_y, grid_z, dim);
        Bxp = Interpolation::linear(Bx, particle, xgp  , yyeep, zyeep, spacing, grid_x, grid_y, grid_z, dim);
        Byp = Interpolation::linear(By, particle, xyeep, ygp  , zyeep, spacing, grid_x, grid_y, grid_z, dim);
        Bzp = Interpolation::linear(Bz, particle, xyeep, yyeep, zgp  , spacing, grid_x, grid_y, grid_z, dim);

        // Remap the fields and the particle momentum on the coordinate-based components using the tetrad
        Metric::contravariant_to_coordinates(particle[0], particle[1], particle[2], Dxp, Dyp, Dzp, spin, coordinates);
        Metric::contravariant_to_coordinates(particle[0], particle[1], particle[2], Bxp, Byp, Bzp, spin, coordinates);

        Metric::covariant_to_coordinates(particle[0]   , particle[1]   , particle[2]   , particle[3]   , particle[4]   , particle[5]   , spin, coordinates);
        Metric::covariant_to_coordinates(particle_t1[0], particle_t1[1], particle_t1[2], particle_t1[3], particle_t1[4], particle_t1[5], spin, coordinates);

        // Regroup the fields remapped on the tetrad into a local array for the Boris pusher
        fields_at_particle[0] = Dxp;
        fields_at_particle[1] = Dyp;
        fields_at_particle[2] = Dzp;
        fields_at_particle[3] = Bxp;
        fields_at_particle[4] = Byp;
        fields_at_particle[5] = Bzp;

        // Compute alpha at the new particle position
        alpha = Metric::get_metric_elements(coordinates, particle[0], particle[1], particle[2], spin).alpha;

        // Update the momentum: u_EM^{n+1/2} -> u_EM^{n+1}
        Pusher::boris(particle, fields_at_particle, 0.5 * alpha * qdt_over_2mc);

        // Apply the radiation-reaction force (if enabled)
        Pusher::radiation_reaction(particle, particle_t1, fields_at_particle, 0.5 * norm_rad_dt);

        // Remap the particle momentum back to covariant components
        Metric::coordinates_to_covariant(particle[0]   , particle[1]   , particle[2]   , particle[3]   , particle[4]   , particle[5]   , spin, coordinates);
        Metric::coordinates_to_covariant(particle_t1[0], particle_t1[1], particle_t1[2], particle_t1[3], particle_t1[4], particle_t1[5], spin, coordinates);

        //---------------------------------------------------------------------------------//
        // Step 6: Deposit the currents: sqrt(h)*J^i in curvilinear coordinates
        Deposition::zigzag(Jx, Jy, Jz, rho, xgp, ygp, zgp, particle_t1, particle, m_charge,
                           spacing, grid_x, grid_y, grid_z, m_dt, dim, dparams.dump_divergences);

        //--------------------------------------------------------------------------------//
        // Step 7: Apply boundary conditions
        Particles::boundary_conditions(particle, xmin, xmax, ymin, ymax, zmin, zmax, m_dt, damp, dim, bc);

        // Only consider non-zero weight particles in the next steps
        if (particle[6] != 0.0) {

            #ifdef WITH_MPI
            //--------------------------------------------------------------------------------//
            // Step 8: Count particles leaving the domain towards each MPI neighbor
            Mpi::compute_Nparticle_out(Nparticle_out, particle[0], particle[1], particle[2], xgp(1), xgp(NCXp+1), ygp(1), ygp(NCYp+1), zgp(1), zgp(NCZp+1), MPI_dim);
            #endif

            // Count active particles
            int index_active = Kokkos::atomic_fetch_add(&count_active_particles(0), 1);

            //--------------------------------------------------------------------------------//
            // Step 9: Copy the particle into the particle buffer array
            for (int j = 0; j < 8; ++j) {
                particles_buffer(index_active, j) = particle[j];
            }

            if (dparams.track_particles) {
            //--------------------------------------------------------------------------------//
            // Step 10: Save tracked particle data
            Tracker::collect_tracked_data(particle, fields_for_tracker, tracked_data, count_track);
            }

        }

    });
    
// Update the number of particles
int count_active_particles_host;
Kokkos::deep_copy(count_active_particles_host, Kokkos::subview(count_active_particles, 0));
this->m_NP = count_active_particles_host;

// Update the particle array from the buffer
zeltron_for("copy_active_particles", 0, count_active_particles_host, KOKKOS_LAMBDA(int i) {
    for (int j = 0; j < 8; ++j) {
        m_particles(i, j) = particles_buffer(i, j);
    }
});

// Merge the tracked data across all MPI processes
if (params.track_particles) {
    Tracker::merge_tracked_data(tracked_data, count_track, tracked_data_time, it, m_mpi->psize, m_mpi->prank);
}

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Particles_gr::~Particles_gr()
{
    
}
