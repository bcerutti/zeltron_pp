//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "fields/fields_sr.hpp"
#include "fields/damping.hpp"
#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Fields_sr::Fields_sr(const Grid *mygrid, Mpi *mpi, const Currents *currents) : Fields(mygrid, mpi, currents)
{

    // Grid points in each direction (MPI domain)
    auto nx = m_mpi->size_x;
    auto ny = m_mpi->size_y;
    auto nz = m_mpi->size_z;

    // Allocate the fields (physical components) on the device
    this->m_Ex = ZeltronArray3D<double>("Ex", nx, ny, nz);
    this->m_Ey = ZeltronArray3D<double>("Ey", nx, ny, nz);
    this->m_Ez = ZeltronArray3D<double>("Ez", nx, ny, nz);

    this->m_Bx = ZeltronArray3D<double>("Bx", nx, ny, nz);
    this->m_By = ZeltronArray3D<double>("By", nx, ny, nz);
    this->m_Bz = ZeltronArray3D<double>("Bz", nx, ny, nz);

    // Allocate the initial fields
    this->m_Ex0 = ZeltronArray3D<double>("Ex0", nx, ny, nz);
    this->m_Ey0 = ZeltronArray3D<double>("Ey0", nx, ny, nz);
    this->m_Ez0 = ZeltronArray3D<double>("Ez0", nx, ny, nz);

    this->m_Bx0 = ZeltronArray3D<double>("Bx0", nx, ny, nz);
    this->m_By0 = ZeltronArray3D<double>("By0", nx, ny, nz);
    this->m_Bz0 = ZeltronArray3D<double>("Bz0", nx, ny, nz);

    // Allocate the components of the buffer field arrays for the field solver on the device
    this->m_Bx1 = ZeltronArray3D<double>("Bx1", nx, ny, nz);
    this->m_By1 = ZeltronArray3D<double>("By1", nx, ny, nz);
    this->m_Bz1 = ZeltronArray3D<double>("Bz1", nx, ny, nz);

    this->m_Ex1 = ZeltronArray3D<double>("Ex1", nx, ny, nz);
    this->m_Ey1 = ZeltronArray3D<double>("Ey1", nx, ny, nz);
    this->m_Ez1 = ZeltronArray3D<double>("Ez1", nx, ny, nz);
    
    // Allocate the divergence of the fields per MPI process
    if (params.dump_divergences) {
        this->divE = ZeltronArray3D<double>("divE", nx, ny, nz);
        this->divB = ZeltronArray3D<double>("divB", nx, ny, nz);
    }

}

//************************************************************************************//
// The FDTD solver
//************************************************************************************//
void Fields_sr::pushE(double it, double step, Setup *setup)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Copy the boundary conditions on the device
    auto bc = setup->bc;

    // Check if anchored boundary for the fields in all directions
    bool is_anchored = (bc.fields_xmin == 6 || bc.fields_xmax == 6 ||
                        bc.fields_ymin == 6 || bc.fields_ymax == 6 ||
                        bc.fields_zmin == 6 || bc.fields_zmax == 6);

    // Load the damping strength
    auto damping_strength = params.damping_strength;

    // Calling the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Calling the currents
    auto Jx = this->m_currents->m_Jx;
    auto Jy = this->m_currents->m_Jy;
    auto Jz = this->m_currents->m_Jz;

    // Calling the fields
    auto m_Ex = this->m_Ex;
    auto m_Ey = this->m_Ey;
    auto m_Ez = this->m_Ez;
    auto m_Bx = this->m_Bx;
    auto m_By = this->m_By;
    auto m_Bz = this->m_Bz;

    // Calling the initial field
    auto m_Ex0 = this->m_Ex0;
    auto m_Ey0 = this->m_Ey0;
    auto m_Ez0 = this->m_Ez0;

    // Call the buffer field to store the covariant components of B
    auto Bx_cov = this->m_Bx1;
    auto By_cov = this->m_By1;
    auto Bz_cov = this->m_Bz1;

    // Calling the time interval
    double c_dt_step = c * this->m_dt * step;
    double four_pi_over_c = 4.*pi / c;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Compute the covariant components of B
    zeltron_for("compute_B_covariant", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {

        // Get the metric elements
        const auto metric_1 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k)); // i    , j+1/2, k+1/2
        const auto metric_2 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k)); // i+1/2, j    , k+1/2
        const auto metric_3 = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  ); // i+1/2, j+1/2, k

        double shxx = Kokkos::sqrt(metric_1.hxx);
        double shyy = Kokkos::sqrt(metric_2.hyy);
        double shzz = Kokkos::sqrt(metric_3.hzz);

        // Covariant B_i
        Bx_cov(i,j,k) = m_Bx(i,j,k) * shxx;
        By_cov(i,j,k) = m_By(i,j,k) * shyy;
        Bz_cov(i,j,k) = m_Bz(i,j,k) * shzz;

    });

    // Update E using the FDTD method in curvilinear coordinates (if applicable)
    zeltron_for("push_Efield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        //--------------------------------------------------------------------------------//
        // Step 1: Get metric elements
        const auto metric_1 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  ); // i+1/2, j    , k
        const auto metric_2 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  ); // i    , j+1/2, k
        const auto metric_3 = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k)); // i    , j    , k+1/2

        // sqrt(hii)
        double shxx = Kokkos::sqrt(metric_1.hxx);
        double shyy = Kokkos::sqrt(metric_2.hyy);
        double shzz = Kokkos::sqrt(metric_3.hzz);
        // sqrt(h)
        double sqrt_h1 = metric_1.sqrt_h;
        double sqrt_h2 = metric_2.sqrt_h;
        double sqrt_h3 = metric_3.sqrt_h;

        //--------------------------------------------------------------------------------//
        // Step 2: Compute the spatial derivatives of the magnetic field covariant components
        double dBy_dz = (dim > 2) ? (By_cov(i, j, k) - By_cov(i  , j  , k-1)) / (zyeep(k) - zyeep(k-1)) / sqrt_h1 : 0.0;
        double dBz_dy = (dim > 1) ? (Bz_cov(i, j, k) - Bz_cov(i  , j-1, k  )) / (yyeep(j) - yyeep(j-1)) / sqrt_h1 : 0.0;
        double dBz_dx = (dim > 0) ? (Bz_cov(i, j, k) - Bz_cov(i-1, j  , k  )) / (xyeep(i) - xyeep(i-1)) / sqrt_h2 : 0.0;
        double dBx_dz = (dim > 2) ? (Bx_cov(i, j, k) - Bx_cov(i  , j  , k-1)) / (zyeep(k) - zyeep(k-1)) / sqrt_h2 : 0.0;
        double dBx_dy = (dim > 1) ? (Bx_cov(i, j, k) - Bx_cov(i  , j-1, k  )) / (yyeep(j) - yyeep(j-1)) / sqrt_h3 : 0.0;
        double dBy_dx = (dim > 0) ? (By_cov(i, j, k) - By_cov(i-1, j  , k  )) / (xyeep(i) - xyeep(i-1)) / sqrt_h3 : 0.0;

        //--------------------------------------------------------------------------------//
        // Step 3: Update E (physical components)
        m_Ex(i,j,k) += c_dt_step * shxx * ((dBz_dy - dBy_dz) - four_pi_over_c * Jx(i,j,k) / sqrt_h1);
        m_Ey(i,j,k) += c_dt_step * shyy * ((dBx_dz - dBz_dx) - four_pi_over_c * Jy(i,j,k) / sqrt_h2);
        m_Ez(i,j,k) += c_dt_step * shzz * ((dBy_dx - dBx_dy) - four_pi_over_c * Jz(i,j,k) / sqrt_h3);

        //--------------------------------------------------------------------------------//
        // Step 4: Apply the damping/matching layers if applicable
        // Compute the damping factor
        double dampE = Damping::factor(damping_strength, xgp(i), ygp(j), zgp(k), bc);

        // Apply the damping to E
        m_Ex(i,j,k) = m_Ex(i,j,k) * dampE + is_anchored * (1.0 - dampE) * m_Ex0(i,j,k);
        m_Ey(i,j,k) = m_Ey(i,j,k) * dampE + is_anchored * (1.0 - dampE) * m_Ey0(i,j,k);
        m_Ez(i,j,k) = m_Ez(i,j,k) * dampE + is_anchored * (1.0 - dampE) * m_Ez0(i,j,k);

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(this->m_Ex);
    m_mpi->fields(this->m_Ey);
    m_mpi->fields(this->m_Ez);
    #endif

    // Apply standard boundary conditions
    this->boundariesE(this->m_Ex, this->m_Ey, this->m_Ez, setup);

    // Apply custom boundary conditions (if applicable)
    setup->custom_boundariesE(it);

}

//************************************************************************************//

void Fields_sr::pushB(double it, double step, Setup *setup)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Copy the boundary conditions on the device
    auto bc = setup->bc;

    // Check if anchored boundary for the fields in all directions
    bool is_anchored = (bc.fields_xmin == 6 || bc.fields_xmax == 6 ||
                        bc.fields_ymin == 6 || bc.fields_ymax == 6 ||
                        bc.fields_zmin == 6 || bc.fields_zmax == 6);

    // Load the damping strength
    auto damping_strength = params.damping_strength;

    // Calling the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Calling the fields
    auto m_Ex = this->m_Ex;
    auto m_Ey = this->m_Ey;
    auto m_Ez = this->m_Ez;
    auto m_Bx = this->m_Bx;
    auto m_By = this->m_By;
    auto m_Bz = this->m_Bz;

    // Calling the initial field
    auto m_Bx0 = this->m_Bx0;
    auto m_By0 = this->m_By0;
    auto m_Bz0 = this->m_Bz0;

    // Calling the buffer field to store the covariant components of E
    auto Ex_cov = this->m_Ex1;
    auto Ey_cov = this->m_Ey1;
    auto Ez_cov = this->m_Ez1;

    // Calling the time interval
    double c_dt_step = c * this->m_dt * step;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Compute the covariant components of E
    zeltron_for("compute_E_covariant", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {

        // Get the metric elements
        const auto metric_1 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  ); // i+1/2, j    , k
        const auto metric_2 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  ); // i    , j+1/2, k
        const auto metric_3 = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k)); // i    , j    , k+1/2

        double shxx = Kokkos::sqrt(metric_1.hxx);
        double shyy = Kokkos::sqrt(metric_2.hyy);
        double shzz = Kokkos::sqrt(metric_3.hzz);

        // Covariant E_i
        Ex_cov(i,j,k) = m_Ex(i,j,k) * shxx;
        Ey_cov(i,j,k) = m_Ey(i,j,k) * shyy;
        Ez_cov(i,j,k) = m_Ez(i,j,k) * shzz;

    });

    // Update B using the FDTD method in curvilinear coordinates (if applicable)
    zeltron_for("push_Bfield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        //--------------------------------------------------------------------------------//
        // Step 1: Get metric elements
        const auto metric_1 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k)); // i    , j+1/2, k+1/2
        const auto metric_2 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k)); // i+1/2, j    , k+1/2
        const auto metric_3 = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  ); // i+1/2, j+1/2, k

        // sqrt(hii)
        double shxx = Kokkos::sqrt(metric_1.hxx);
        double shyy = Kokkos::sqrt(metric_2.hyy);
        double shzz = Kokkos::sqrt(metric_3.hzz);
        // sqrt(h)
        double sqrt_h1 = metric_1.sqrt_h;
        double sqrt_h2 = metric_2.sqrt_h;
        double sqrt_h3 = metric_3.sqrt_h;

        //--------------------------------------------------------------------------------//
        // Step 2: Compute the spatial derivatives of the electric field covariant components
        double dEy_dz = (dim > 2) ? (Ey_cov(i  , j  , k+1) - Ey_cov(i, j, k)) / (zgp(k+1) - zgp(k)) / sqrt_h1 : 0.0;
        double dEz_dy = (dim > 1) ? (Ez_cov(i  , j+1, k  ) - Ez_cov(i, j, k)) / (ygp(j+1) - ygp(j)) / sqrt_h1 : 0.0;
        double dEz_dx = (dim > 0) ? (Ez_cov(i+1, j  , k  ) - Ez_cov(i, j, k)) / (xgp(i+1) - xgp(i)) / sqrt_h2 : 0.0;
        double dEx_dz = (dim > 2) ? (Ex_cov(i  , j  , k+1) - Ex_cov(i, j, k)) / (zgp(k+1) - zgp(k)) / sqrt_h2 : 0.0;
        double dEx_dy = (dim > 1) ? (Ex_cov(i  , j+1, k  ) - Ex_cov(i, j, k)) / (ygp(j+1) - ygp(j)) / sqrt_h3 : 0.0;
        double dEy_dx = (dim > 0) ? (Ey_cov(i+1, j  , k  ) - Ey_cov(i, j, k)) / (xgp(i+1) - xgp(i)) / sqrt_h3 : 0.0;

        //--------------------------------------------------------------------------------//
        // Step 3: Update B (physical components)
        m_Bx(i,j,k) += c_dt_step * shxx * (dEy_dz - dEz_dy);
        m_By(i,j,k) += c_dt_step * shyy * (dEz_dx - dEx_dz);
        m_Bz(i,j,k) += c_dt_step * shzz * (dEx_dy - dEy_dx);

        //--------------------------------------------------------------------------------//
        // Step 4: Apply the damping/matching layers if applicable
        // Compute the damping factor
        double dampB = Damping::factor(damping_strength, xgp(i), ygp(j), zgp(k), bc);

        // Apply the damping to B
        m_Bx(i,j,k) = m_Bx(i,j,k) * dampB + is_anchored * (1.0 - dampB) * m_Bx0(i,j,k);
        m_By(i,j,k) = m_By(i,j,k) * dampB + is_anchored * (1.0 - dampB) * m_By0(i,j,k);
        m_Bz(i,j,k) = m_Bz(i,j,k) * dampB + is_anchored * (1.0 - dampB) * m_Bz0(i,j,k);

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(this->m_Bx);
    m_mpi->fields(this->m_By);
    m_mpi->fields(this->m_Bz);
    #endif

    // Apply standard boundary conditions
    this->boundariesB(this->m_Bx, this->m_By, this->m_Bz, setup);

    // Apply custom boundary conditions (if applicable)
    setup->custom_boundariesB(it);

}

//************************************************************************************//
// Compute the divergence of the fields
//************************************************************************************//
void Fields_sr::divergence()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Call the fields
    auto Ex = this->m_Ex;
    auto Ey = this->m_Ey;
    auto Ez = this->m_Ez;
    auto Bx = this->m_Bx;
    auto By = this->m_By;
    auto Bz = this->m_Bz;

    // Call buffer fields
    auto Ex_temp = this->m_Ex1;
    auto Ey_temp = this->m_Ey1;
    auto Ez_temp = this->m_Ez1;
    auto Bx_temp = this->m_Bx1;
    auto By_temp = this->m_By1;
    auto Bz_temp = this->m_Bz1;

    // Simulation dimension
    auto dim = m_mpi->dim;

    // divE, divB
    auto divE = this->divE;
    auto divB = this->divB;

    // Load the grids
    // Nodal grid
    auto xgp = m_grid->xgp;
    auto ygp = m_grid->ygp;
    auto zgp = m_grid->zgp;
    // Yee grid
    auto xyeep = m_grid->xyeep;
    auto yyeep = m_grid->yyeep;
    auto zyeep = m_grid->zyeep;

    // First compute sqrt(h)*E^i and sqrt(h)*B^i
    zeltron_for("compute_sqrt_h_E_B", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {

        // Get metric elements
        const auto metric_Ex = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  ); // i+1/2, j    , k
        const auto metric_Ey = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  ); // i    , j+1/2, k
        const auto metric_Ez = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k)); // i    , j    , k+1/2
        const auto metric_Bx = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k)); // i    , j+1/2, k+1/2
        const auto metric_By = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k)); // i+1/2, j    , k+1/2
        const auto metric_Bz = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  ); // i+1/2, j+1/2, k
            
        // We need to convert physical components to contravariant components
        // sqrt(h_ii)
        double shxx_Ex = Kokkos::sqrt(metric_Ex.hxx);
        double shyy_Ey = Kokkos::sqrt(metric_Ey.hyy);
        double shzz_Ez = Kokkos::sqrt(metric_Ez.hzz);
        double shxx_Bx = Kokkos::sqrt(metric_Bx.hxx);
        double shyy_By = Kokkos::sqrt(metric_By.hyy);
        double shzz_Bz = Kokkos::sqrt(metric_Bz.hzz);

        // E^i * sqrt(h) and B^i * sqrt(h)
        Ex_temp(i,j,k) = Ex(i,j,k) * metric_Ex.sqrt_h / shxx_Ex;
        Ey_temp(i,j,k) = Ey(i,j,k) * metric_Ey.sqrt_h / shyy_Ey;
        Ez_temp(i,j,k) = Ez(i,j,k) * metric_Ez.sqrt_h / shzz_Ez;
        Bx_temp(i,j,k) = Bx(i,j,k) * metric_Bx.sqrt_h / shxx_Bx;
        By_temp(i,j,k) = By(i,j,k) * metric_By.sqrt_h / shyy_By;
        Bz_temp(i,j,k) = Bz(i,j,k) * metric_Bz.sqrt_h / shzz_Bz;

    });

    // Initialize
    Kokkos::deep_copy(divE, 0.0);
    Kokkos::deep_copy(divB, 0.0);

    // Computes divE * sqrt(h)
    zeltron_for("compute_divE", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        double dEx_dx =             (Ex_temp(i,j,k) - Ex_temp(i-1,j,k)) / (xyeep(i) - xyeep(i-1));
        double dEy_dy = (dim > 1) ? (Ey_temp(i,j,k) - Ey_temp(i,j-1,k)) / (yyeep(j) - yyeep(j-1)) : 0.0;
        double dEz_dz = (dim > 2) ? (Ez_temp(i,j,k) - Ez_temp(i,j,k-1)) / (zyeep(k) - zyeep(k-1)) : 0.0;

        divE(i,j,k) = dEx_dx + dEy_dy + dEz_dz;

    });

    // Computes divB * sqrt(h)
    zeltron_for("compute_divB", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        double dBx_dx =             (Bx_temp(i+1,j,k) - Bx_temp(i,j,k)) / (xgp(i+1) - xgp(i));
        double dBy_dy = (dim > 1) ? (By_temp(i,j+1,k) - By_temp(i,j,k)) / (ygp(j+1) - ygp(j)) : 0.0;
        double dBz_dz = (dim > 2) ? (Bz_temp(i,j,k+1) - Bz_temp(i,j,k)) / (zgp(k+1) - zgp(k)) : 0.0;

        divB(i,j,k) = dBx_dx + dBy_dy + dBz_dz;

    });

}

//************************************************************************************//
// Compute the magnetic flux function (for 2D simulations)
//************************************************************************************//

void Fields_sr::magnetic_flux_function()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Calling the field
    auto Bx = this->m_Bx;

    // Load the grid
    auto xgp   = m_grid->xgp;
    auto ygp   = m_grid->ygp;
    auto yyeep = m_grid->yyeep;
    auto zyeep = m_grid->zyeep;

    // Magnetic flux function
    auto flux_function = this->flux_function;

    // Initialize
    Kokkos::deep_copy(flux_function, 0.0);

    auto i_min = m_mpi->i_min;
    auto i_max = m_mpi->i_max;
    auto j_min = m_mpi->j_min;
    auto j_max = m_mpi->j_max;
    auto k_min = m_mpi->k_min;
    auto k_max = m_mpi->k_max;

    //--------------------------------------------------------------------------------//
    // Cartesian coordinates: 
    // Reconstruct Psi from dPsi/dy = Bx  and  dPsi/dx = -By
    // step 1: integrate  Bx along y for the first column (i_min)
    // step 2: integrate -By along x for the remaining columns
    //--------------------------------------------------------------------------------//
    if (coordinates == Metric::CoordSystem::Cartesian) {

        auto By = this->m_By;

        // Sequential in (i,j)
        zeltron_for("compute_flux_function_cartesian", k_min, k_max, KOKKOS_LAMBDA(int k) {

            for (int j = j_min; j < j_max; ++j) {

                // First column: integrate Bx along y
                flux_function(i_min, j, k) = flux_function(i_min, j-1, k) + Bx(i_min, j-1, k) * (ygp(j) - ygp(j-1));

                // Remaining columns: integrate -By along x
                for (int i = i_min + 1; i < i_max; ++i) {
                    flux_function(i, j, k) = flux_function(i-1, j, k) - By(i-1, j, k) * (xgp(i) - xgp(i-1));
                }

            }
            
        });
    }

    //--------------------------------------------------------------------------------//
    // Curvilinear coordinates: axisymmetric cylindrical or spherical coordinates
    //   Psi(x,y) = int_0^y sqrt(h) B^x dy'
    //--------------------------------------------------------------------------------//
    else if (coordinates == Metric::CoordSystem::Cylindrical || coordinates == Metric::CoordSystem::Spherical) {

        // Sequential accumulation along j is required; parallelise over (i,k) only.
        zeltron_for("compute_flux_function", i_min, i_max, k_min, k_max, KOKKOS_LAMBDA(int i, int k) {
            
            for (int j = j_min; j < j_max; ++j) {

                // Get metric elements
                const auto metric = Metric::get_metric_elements(coordinates, xgp(i), yyeep(j-1), zyeep(k)); // i, j-1/2, k+1/2

                // We need to convert physical "Bx" to B^x first
                double shxx = Kokkos::sqrt(metric.hxx);
                flux_function(i,j,k) = flux_function(i,j-1,k) + metric.sqrt_h * Bx(i,j-1,k) * (ygp(j) - ygp(j-1)) / shxx;
            }

        });
    }

    #ifdef WITH_MPI
        // Apply MPI communications to recover a globally consistent magnetic flux function.
        // First reconstruct continuity along y (same x-column of MPI ranks),
        // then along x (same y-row of MPI ranks).

        auto j_last = j_max - 2;
        auto prank  = m_mpi->prank;
        auto coord_y = m_mpi->coords[1];
        
        // --------------------------------------
        // Pass 1: offsets along y (depends on i)
        // --------------------------------------
        // Extract the y-boundary values of the flux function
        auto local_start_y = ZeltronArray1D<double>("local_start_y", m_mpi->size_x);
        auto local_end_y   = ZeltronArray1D<double>("local_end_y"  , m_mpi->size_x);

        zeltron_for("extract_boundaries_y", i_min, i_max, KOKKOS_LAMBDA(int i) {
            local_start_y(i) = flux_function(i, j_min , k_min);
            local_end_y(i)   = flux_function(i, j_last, k_min);
        });

        // Gather all boundaries from all MPI processes
        auto all_start_y = ZeltronArray2D<double>("all_start_y", m_mpi->psize, m_mpi->size_x);
        auto all_end_y   = ZeltronArray2D<double>("all_end_y"  , m_mpi->psize, m_mpi->size_x);

        MPI_Allgather(local_start_y.data(), m_mpi->size_x, MPI_DOUBLE, all_start_y.data(), m_mpi->size_x, MPI_DOUBLE, MPI_COMM_WORLD);
        MPI_Allgather(local_end_y.data()  , m_mpi->size_x, MPI_DOUBLE, all_end_y.data()  , m_mpi->size_x, MPI_DOUBLE, MPI_COMM_WORLD);

        // Compute the offset for each MPI process        
        auto offset_y = ZeltronArray1D<double>("offset_y", m_mpi->size_x);

        zeltron_for("compute_offset_y", i_min, i_max, KOKKOS_LAMBDA(int i) {
            
            int row_start = prank - coord_y; // first rank of this x-column (same x, y=0)
            double desired_start = all_start_y(row_start, i);

            for (int iproc = row_start; iproc < prank; ++iproc) {
                desired_start += all_end_y(iproc, i) - all_start_y(iproc, i);
            }

            offset_y(i) = desired_start - local_start_y(i);

        });

        // Apply y-offset and compute the full magnetic flux function
        zeltron_for("apply_offset_y", i_min, i_max, j_min, j_max, k_min, k_max, KOKKOS_LAMBDA(int i, int j, int k) {
            flux_function(i,j,k) += offset_y(i);
        });

        if (coordinates == Metric::CoordSystem::Cartesian) {
            // --------------------------------------
            // Pass 2: offsets along x (depends on j)
            // --------------------------------------
            // For rank numbering rank = x * NPY + y (reorder=0 in topology setup),
            // ranks aligned along x for a fixed y are separated by NPY.

            auto i_last = i_max - 2;

            // Extract the x-boundary values of the flux function
            auto npy_stride = (params.NPY > 0) ? params.NPY : 1;
            auto local_start_x = ZeltronArray1D<double>("local_start_x", m_mpi->size_y);
            auto local_end_x   = ZeltronArray1D<double>("local_end_x"  , m_mpi->size_y);

            zeltron_for("extract_boundaries_x", j_min, j_max, KOKKOS_LAMBDA(int j) {
                local_start_x(j) = flux_function(i_min , j, k_min);
                local_end_x(j)   = flux_function(i_last, j, k_min);
            });

            // Gather all boundaries from all MPI processes
            auto all_start_x = ZeltronArray2D<double>("all_start_x", m_mpi->psize, m_mpi->size_y);
            auto all_end_x   = ZeltronArray2D<double>("all_end_x"  , m_mpi->psize, m_mpi->size_y);

            MPI_Allgather(local_start_x.data(), m_mpi->size_y, MPI_DOUBLE, all_start_x.data(), m_mpi->size_y, MPI_DOUBLE, MPI_COMM_WORLD);
            MPI_Allgather(local_end_x.data()  , m_mpi->size_y, MPI_DOUBLE, all_end_x.data()  , m_mpi->size_y, MPI_DOUBLE, MPI_COMM_WORLD);

            // Compute the offset for each MPI process
            auto offset_x = ZeltronArray1D<double>("offset_x", m_mpi->size_y);

            zeltron_for("compute_offset_x", j_min, j_max, KOKKOS_LAMBDA(int j) {
                
                int col_start = coord_y; // first rank of this y-row (x=0, same y)
                double desired_start = all_start_x(col_start, j);

                for (int iproc = col_start; iproc < prank; iproc += npy_stride) {
                    desired_start += all_end_x(iproc, j) - all_start_x(iproc, j);
                }

                offset_x(j) = desired_start - local_start_x(j);

            });

            // Apply x-offset and compute the full magnetic flux function
            zeltron_for("apply_offset_x", i_min, i_max, j_min, j_max, k_min, k_max, KOKKOS_LAMBDA(int i, int j, int k) {
                flux_function(i,j,k) += offset_x(j);
            });
        }

    #endif

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Fields_sr::~Fields_sr()
{

}
