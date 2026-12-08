//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "fields/fields_gr.hpp"
#include "fields/damping.hpp"
#include "setups/setup.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Fields_gr::Fields_gr(const Grid *mygrid, Mpi *mpi, const Currents *currents) : Fields(mygrid, mpi, currents)
{
    
    // Grid points in each direction (MPI domain)
    auto nx = m_mpi->size_x;
    auto ny = m_mpi->size_y;
    auto nz = m_mpi->size_z;

    // Allocate the fields D^i and B^i on the device
    this->m_Dx = ZeltronArray3D<double>("Dx", nx, ny, nz);
    this->m_Dy = ZeltronArray3D<double>("Dy", nx, ny, nz);
    this->m_Dz = ZeltronArray3D<double>("Dz", nx, ny, nz);

    this->m_Bx = ZeltronArray3D<double>("Bx", nx, ny, nz);
    this->m_By = ZeltronArray3D<double>("By", nx, ny, nz);
    this->m_Bz = ZeltronArray3D<double>("Bz", nx, ny, nz);

    // Allocate the E_i and H_i field components on the device
    this->m_Ex = ZeltronArray3D<double>("Ex", nx, ny, nz);
    this->m_Ey = ZeltronArray3D<double>("Ey", nx, ny, nz);
    this->m_Ez = ZeltronArray3D<double>("Ez", nx, ny, nz);

    this->m_Hx = ZeltronArray3D<double>("Hx", nx, ny, nz);
    this->m_Hy = ZeltronArray3D<double>("Hy", nx, ny, nz);
    this->m_Hz = ZeltronArray3D<double>("Hz", nx, ny, nz);

    // Allocate the buffer fields D^i and B^i on the device
    this->m_Dx1 = ZeltronArray3D<double>("Dx1", nx, ny, nz);
    this->m_Dy1 = ZeltronArray3D<double>("Dy1", nx, ny, nz);
    this->m_Dz1 = ZeltronArray3D<double>("Dz1", nx, ny, nz);
    
    this->m_Bx1 = ZeltronArray3D<double>("Bx1", nx, ny, nz);
    this->m_By1 = ZeltronArray3D<double>("By1", nx, ny, nz);
    this->m_Bz1 = ZeltronArray3D<double>("Bz1", nx, ny, nz);

    // Allocate the initial fields D^i and B^i on the device
    this->m_Dx0 = ZeltronArray3D<double>("Dx0", nx, ny, nz);
    this->m_Dy0 = ZeltronArray3D<double>("Dy0", nx, ny, nz);
    this->m_Dz0 = ZeltronArray3D<double>("Dz0", nx, ny, nz);
    
    this->m_Bx0 = ZeltronArray3D<double>("Bx0", nx, ny, nz);
    this->m_By0 = ZeltronArray3D<double>("By0", nx, ny, nz);
    this->m_Bz0 = ZeltronArray3D<double>("Bz0", nx, ny, nz);

    // Allocate the divergence of the fields per MPI process
    if (params.dump_divergences) {
        this->divD = ZeltronArray3D<double>("divD", nx, ny, nz);
        this->divB = ZeltronArray3D<double>("divB", nx, ny, nz);
    }

    // Allocate the metric determinants on the yee mesh
    this->shDx = ZeltronArray3D<double>("shDx", nx, ny, nz);
    this->shDy = ZeltronArray3D<double>("shDy", nx, ny, nz);
    this->shDz = ZeltronArray3D<double>("shDz", nx, ny, nz);
    this->shBx = ZeltronArray3D<double>("shBx", nx, ny, nz);
    this->shBy = ZeltronArray3D<double>("shBy", nx, ny, nz);
    this->shBz = ZeltronArray3D<double>("shBz", nx, ny, nz);

    // Fill the metric determinants on the yee mesh
    this->fill_metric_determinants();

}

//************************************************************************************//
// Fill metric determinants on the Yee mesh for the computeE and computeH methods
//************************************************************************************//
void Fields_gr::fill_metric_determinants()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Call the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Load the metric determinants on the yee mesh
    auto shDx = this->shDx;
    auto shDy = this->shDy;
    auto shDz = this->shDz;
    auto shBx = this->shBx;
    auto shBy = this->shBy;
    auto shBz = this->shBz;

    // Fill the metric determinants arrays
    zeltron_for("fill_metric", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        shDx(i,j,k) = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  , spin).sqrt_htilde; // i+1/2, j    , k
        shDy(i,j,k) = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  , spin).sqrt_htilde; // i    , j+1/2, k
        shDz(i,j,k) = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k), spin).sqrt_htilde; // i    , j    , k+1/2

        shBx(i,j,k) = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k), spin).sqrt_htilde; // i    , j+1/2, k+1/2
        shBy(i,j,k) = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k), spin).sqrt_htilde; // i+1/2, j    , k+1/2
        shBz(i,j,k) = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  , spin).sqrt_htilde; // i+1/2, j+1/2, k

    });

}

//************************************************************************************//
// The FDTD solver
//************************************************************************************//
void Fields_gr::GRpushD(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                        ZeltronArray3D<double> &Jx, ZeltronArray3D<double> &Jy, ZeltronArray3D<double> &Jz, double it, double step, Setup *setup)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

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

    // Calling the fields H_i
    auto m_Hx = this->m_Hx;
    auto m_Hy = this->m_Hy;
    auto m_Hz = this->m_Hz;

    // Calling the initial field
    auto Dx0 = this->m_Dx0;
    auto Dy0 = this->m_Dy0;
    auto Dz0 = this->m_Dz0;

    // Calling the time interval
    double c_dt_step = c * this->m_dt * step;
    double four_pi_over_c = 4.*pi / c;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Update D using the FDTD method in GR
    zeltron_for("push_Dfield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        //--------------------------------------------------------------------------------//
        // Step 1: Get metric elements
        auto metric_1 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  , spin); // i+1/2, j    , k
        auto metric_2 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  , spin); // i    , j+1/2, k
        auto metric_3 = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k), spin); // i    , j    , k+1/2

        // sqrt(h)
        double sqrt_h1 = metric_1.sqrt_h;
        double sqrt_h2 = metric_2.sqrt_h;
        double sqrt_h3 = metric_3.sqrt_h;

        //--------------------------------------------------------------------------------//
        // Step 2: Compute the spatial derivatives of the magnetic field
        double dHy_dz = (dim > 2) ? (m_Hy(i, j, k) - m_Hy(i  , j  , k-1)) / (zyeep(k) - zyeep(k-1)) / sqrt_h1 : 0.0;
        double dHz_dy = (dim > 1) ? (m_Hz(i, j, k) - m_Hz(i  , j-1, k  )) / (yyeep(j) - yyeep(j-1)) / sqrt_h1 : 0.0;
        double dHz_dx = (dim > 0) ? (m_Hz(i, j, k) - m_Hz(i-1, j  , k  )) / (xyeep(i) - xyeep(i-1)) / sqrt_h2 : 0.0;
        double dHx_dz = (dim > 2) ? (m_Hx(i, j, k) - m_Hx(i  , j  , k-1)) / (zyeep(k) - zyeep(k-1)) / sqrt_h2 : 0.0;
        double dHx_dy = (dim > 1) ? (m_Hx(i, j, k) - m_Hx(i  , j-1, k  )) / (yyeep(j) - yyeep(j-1)) / sqrt_h3 : 0.0;
        double dHy_dx = (dim > 0) ? (m_Hy(i, j, k) - m_Hy(i-1, j  , k  )) / (xyeep(i) - xyeep(i-1)) / sqrt_h3 : 0.0;

        //--------------------------------------------------------------------------------//
        // Step 3: Update D^i
        Dx(i,j,k) += c_dt_step * ((dHz_dy - dHy_dz) - four_pi_over_c * Jx(i,j,k) / sqrt_h1);
        Dy(i,j,k) += c_dt_step * ((dHx_dz - dHz_dx) - four_pi_over_c * Jy(i,j,k) / sqrt_h2);
        Dz(i,j,k) += c_dt_step * ((dHy_dx - dHx_dy) - four_pi_over_c * Jz(i,j,k) / sqrt_h3);

        //--------------------------------------------------------------------------------//
        // Step 4: Apply the damping/matching layers if applicable
        // Compute the damping factor
        double dampD = Damping::factor(damping_strength, xgp(i), ygp(j), zgp(k), bc);

        // Apply the damping to D^i
        Dx(i,j,k) = Dx(i,j,k) * dampD + is_anchored * (1.0 - dampD) * Dx0(i,j,k);
        Dy(i,j,k) = Dy(i,j,k) * dampD + is_anchored * (1.0 - dampD) * Dy0(i,j,k);
        Dz(i,j,k) = Dz(i,j,k) * dampD + is_anchored * (1.0 - dampD) * Dz0(i,j,k);

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(Dx);
    m_mpi->fields(Dy);
    m_mpi->fields(Dz);
    #endif

    // Apply standard boundary conditions
    this->boundariesE(Dx, Dy, Dz, setup);

}

//************************************************************************************//

void Fields_gr::GRpushB(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz, double it, double step, Setup *setup)
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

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

    // Calling the fields E_i
    auto m_Ex = this->m_Ex;
    auto m_Ey = this->m_Ey;
    auto m_Ez = this->m_Ez;

    // Calling the initial field
    auto Bx0 = this->m_Bx0;
    auto By0 = this->m_By0;
    auto Bz0 = this->m_Bz0;
    
    // Calling the time interval
    double c_dt_step = c * this->m_dt * step;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Update B using the FDTD method in curvilinear coordinates (if applicable)
    zeltron_for("push_Bfield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        //--------------------------------------------------------------------------------//
        // Step 1: Get metric elements
        auto metric_1 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k), spin); // i    , j+1/2, k+1/2
        auto metric_2 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k), spin); // i+1/2, j    , k+1/2
        auto metric_3 = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  , spin); // i+1/2, j+1/2, k

        // sqrt(h)
        double sqrt_h1 = metric_1.sqrt_h;
        double sqrt_h2 = metric_2.sqrt_h;
        double sqrt_h3 = metric_3.sqrt_h;

        //--------------------------------------------------------------------------------//
        // Step 2: Compute the spatial derivatives of the electric field
        double dEy_dz = (dim > 2) ? (m_Ey(i  , j  , k+1) - m_Ey(i, j, k)) / (zgp(k+1) - zgp(k)) / sqrt_h1 : 0.0;
        double dEz_dy = (dim > 1) ? (m_Ez(i  , j+1, k  ) - m_Ez(i, j, k)) / (ygp(j+1) - ygp(j)) / sqrt_h1 : 0.0;
        double dEz_dx = (dim > 0) ? (m_Ez(i+1, j  , k  ) - m_Ez(i, j, k)) / (xgp(i+1) - xgp(i)) / sqrt_h2 : 0.0;
        double dEx_dz = (dim > 2) ? (m_Ex(i  , j  , k+1) - m_Ex(i, j, k)) / (zgp(k+1) - zgp(k)) / sqrt_h2 : 0.0;
        double dEx_dy = (dim > 1) ? (m_Ex(i  , j+1, k  ) - m_Ex(i, j, k)) / (ygp(j+1) - ygp(j)) / sqrt_h3 : 0.0;
        double dEy_dx = (dim > 0) ? (m_Ey(i+1, j  , k  ) - m_Ey(i, j, k)) / (xgp(i+1) - xgp(i)) / sqrt_h3 : 0.0;

        //--------------------------------------------------------------------------------//
        // Step 3: Update B^i
        Bx(i,j,k) += c_dt_step * (dEy_dz - dEz_dy);
        By(i,j,k) += c_dt_step * (dEz_dx - dEx_dz);
        Bz(i,j,k) += c_dt_step * (dEx_dy - dEy_dx);

        //--------------------------------------------------------------------------------//
        // Step 4: Apply the damping/matching layers if applicable
        // Compute the damping factor
        double dampB = Damping::factor(damping_strength, xgp(i), ygp(j), zgp(k), bc);

        // Apply the damping to B
        Bx(i,j,k) = Bx(i,j,k) * dampB + is_anchored * (1.0 - dampB) * Bx0(i,j,k) ;
        By(i,j,k) = By(i,j,k) * dampB + is_anchored * (1.0 - dampB) * By0(i,j,k) ;
        Bz(i,j,k) = Bz(i,j,k) * dampB + is_anchored * (1.0 - dampB) * Bz0(i,j,k) ;

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(Bx);
    m_mpi->fields(By);
    m_mpi->fields(Bz);
    #endif

    // Apply standard boundary conditions
    this->boundariesB(Bx, By, Bz, setup);

}

//************************************************************************************//
// Compute the auxiliary fields E_i and H_i
//************************************************************************************//

void Fields_gr::computeE(ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz, 
                         ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz,
                         Setup *setup)
{
    
    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Calling the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Calling the fields E_i
    auto m_Ex = this->m_Ex;
    auto m_Ey = this->m_Ey;
    auto m_Ez = this->m_Ez;

    // Calling the metric determinants on the yee mesh
    auto shDx = this->shDx;
    auto shDy = this->shDy;
    auto shDz = this->shDz;
    auto shBx = this->shBx;
    auto shBy = this->shBy;
    auto shBz = this->shBz;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Check dimensions
    bool is2D = (dim > 1);
    bool is3D = (dim > 2);

    // Compute E_i from D^i and B^i in GR
    zeltron_for("compute_Efield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {
        
        //--------------------------------------------------------------------------------//
        // Step 1: Load metric elements
        //--------------------------------------------------------------------------------//
        
        auto m1 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  , spin); // i+1/2, j    , k
        auto m2 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  , spin); // i    , j+1/2, k
        auto m3 = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k), spin); // i    , j    , k+1/2

        //--------------------------------------------------------------------------------//
        // Step 2: Convert D^i to D_i: D_i = h_ij D^j
        //--------------------------------------------------------------------------------//
        // D_x = h_xx * D^x + h_xy * D^y + h_xz * D^z

        // h_xx * D^x
        double hxx_Dx = m1.hxx * Dx(i,j,k);
        
        // h_xy * D^y
        double hxy_Dy = m1.hxy * (shDy(i  ,j,k) * Dy(i  ,j,k) + is2D * shDy(i  ,j-1,k) * Dy(i  ,j-1,k) +
                                  shDy(i+1,j,k) * Dy(i+1,j,k) + is2D * shDy(i+1,j-1,k) * Dy(i+1,j-1,k)) /
                                 (shDy(i,j,k) + is2D * shDy(i,j-1,k) + shDy(i+1,j,k) + is2D * shDy(i+1,j-1,k));
        
        // h_xz * D^z
        double hxz_Dz = m1.hxz * (shDz(i  ,j,k) * Dz(i  ,j,k) + is3D * shDz(i  ,j,k-1) * Dz(i  ,j,k-1) + 
                                  shDz(i+1,j,k) * Dz(i+1,j,k) + is3D * shDz(i+1,j,k-1) * Dz(i+1,j,k-1)) /
                                 (shDz(i,j,k) + is3D * shDz(i,j,k-1) + shDz(i+1,j,k) + is3D * shDz(i+1,j,k-1));
        
        // D_x at i+1/2, j, k
        double Dx_cov = hxx_Dx + hxy_Dy + hxz_Dz;

        //--------------------------------------------------------------------------------//
        // D_y = h_xy * D^x + h_yy * D^y + h_yz * D^z

        // h_xy * D^x
        double hxy_Dx = m2.hxy * (       shDx(i,j  ,k) * Dx(i,j  ,k) +        shDx(i-1,j  ,k) * Dx(i-1,j  ,k) +
                                  is2D * shDx(i,j+1,k) * Dx(i,j+1,k) + is2D * shDx(i-1,j+1,k) * Dx(i-1,j+1,k)) /
                                 (shDx(i,j,k) + shDx(i-1,j,k) + is2D * shDx(i,j+1,k) + is2D * shDx(i-1,j+1,k));

        // h_yy * D^y
        double hyy_Dy = m2.hyy * Dy(i,j,k);

        // h_yz * D^z
        double hyz_Dz = m2.hyz * (       shDz(i,j  ,k) * Dz(i,j  ,k) + is3D * shDz(i,j  ,k-1) * Dz(i,j  ,k-1) +
                                  is2D * shDz(i,j+1,k) * Dz(i,j+1,k) + is3D * shDz(i,j+1,k-1) * Dz(i,j+1,k-1)) /
                                 (shDz(i,j,k) + is3D * shDz(i,j,k-1) + is2D * shDz(i,j+1,k) + is3D * shDz(i,j+1,k-1));

        // D_y at i, j+1/2, k
        double Dy_cov = hxy_Dx + hyy_Dy + hyz_Dz;

        //--------------------------------------------------------------------------------//
        // D_z = h_xz * D^x + h_yz * D^y + h_zz * D^z

        // h_xz * D^x
        double hxz_Dx = m3.hxz * (       shDx(i,j,k  ) * Dx(i,j,k  ) +        shDx(i-1,j,k  ) * Dx(i-1,j,k  ) +
                                  is3D * shDx(i,j,k+1) * Dx(i,j,k+1) + is3D * shDx(i-1,j,k+1) * Dx(i-1,j,k+1)) /
                                 (shDx(i,j,k) + shDx(i-1,j,k) + is3D * shDx(i,j,k+1) + is3D * shDx(i-1,j,k+1));

        // h_yz * D^y
        double hyz_Dy = m3.hyz * (       shDy(i,j,k  ) * Dy(i,j,k  ) + is2D * shDy(i,j-1,k  ) * Dy(i,j-1,k  ) +
                                  is3D * shDy(i,j,k+1) * Dy(i,j,k+1) + is3D * shDy(i,j-1,k+1) * Dy(i,j-1,k+1)) /
                                 (shDy(i,j,k) + is2D * shDy(i,j-1,k) + is3D * shDy(i,j,k+1) + is3D * shDy(i,j-1,k+1));

        // h_zz * D^z
        double hzz_Dz = m3.hzz * Dz(i,j,k);

        // D_z at i, j, k+1/2
        double Dz_cov = hxz_Dx + hyz_Dy + hzz_Dz;

        //--------------------------------------------------------------------------------//
        // Step 3: E_i = alpha * D_i + (beta×B)_i
        //--------------------------------------------------------------------------------//

        // E_x = alpha * D_x + sqrt(h) * (beta^y B^z - beta^z B^y)
        double betay_Bz = m1.beta_y * (shBz(i,j,k) * Bz(i,j,k) + is2D * shBz(i,j-1,k) * Bz(i,j-1,k)) /
                                      (shBz(i,j,k) + is2D * shBz(i,j-1,k));

        double betaz_By = m1.beta_z * (shBy(i,j,k) * By(i,j,k) + is3D * shBy(i,j,k-1) * By(i,j,k-1)) /
                                      (shBy(i,j,k) + is3D * shBy(i,j,k-1));

        m_Ex(i,j,k) = m1.alpha * Dx_cov + m1.sqrt_h * (betay_Bz - betaz_By);

        // E_y = alpha * D_y + sqrt(h) * (beta^z B^x - beta^x B^z)
        double betaz_Bx = m2.beta_z * (shBx(i,j,k) * Bx(i,j,k) + is3D * shBx(i,j,k-1) * Bx(i,j,k-1)) /
                                      (shBx(i,j,k) + is3D * shBx(i,j,k-1));

        double betax_Bz = m2.beta_x * (shBz(i,j,k) * Bz(i,j,k) + shBz(i-1,j,k) * Bz(i-1,j,k)) /
                                      (shBz(i,j,k) + shBz(i-1,j,k));

        m_Ey(i,j,k) = m2.alpha * Dy_cov + m2.sqrt_h * (betaz_Bx - betax_Bz);

        // E_z = alpha * D_z + sqrt(h) * (beta^x B^y - beta^y B^x)
        double betax_By = m3.beta_x * (shBy(i,j,k) * By(i,j,k) + shBy(i-1,j,k) * By(i-1,j,k)) / 
                                      (shBy(i,j,k) + shBy(i-1,j,k));

        double betay_Bx = m3.beta_y * (shBx(i,j,k) * Bx(i,j,k) + is2D * shBx(i,j-1,k) * Bx(i,j-1,k)) /
                                      (shBx(i,j,k) + is2D * shBx(i,j-1,k));
                                      
        m_Ez(i,j,k) = m3.alpha * Dz_cov + m3.sqrt_h * (betax_By - betay_Bx);

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(this->m_Ex);
    m_mpi->fields(this->m_Ey);
    m_mpi->fields(this->m_Ez);
    #endif

    // Apply standard boundary conditions
    this->boundariesE(this->m_Ex, this->m_Ey, this->m_Ez, setup);

}

//************************************************************************************//

void Fields_gr::computeH(ZeltronArray3D<double> &Bx, ZeltronArray3D<double> &By, ZeltronArray3D<double> &Bz,
                         ZeltronArray3D<double> &Dx, ZeltronArray3D<double> &Dy, ZeltronArray3D<double> &Dz,
                         Setup *setup)
{
    
    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Calling the grid
    auto xgp   = this->m_grid->xgp;
    auto ygp   = this->m_grid->ygp;
    auto zgp   = this->m_grid->zgp;
    auto xyeep = this->m_grid->xyeep;
    auto yyeep = this->m_grid->yyeep;
    auto zyeep = this->m_grid->zyeep;

    // Calling the fields H_i, B^i and D^i
    auto m_Hx = this->m_Hx;
    auto m_Hy = this->m_Hy;
    auto m_Hz = this->m_Hz;

    // Calling the metric determinants on the yee mesh
    auto shDx = this->shDx;
    auto shDy = this->shDy;
    auto shDz = this->shDz;
    auto shBx = this->shBx;
    auto shBy = this->shBy;
    auto shBz = this->shBz;

    // Simulation dimensions
    int dim = this->m_mpi->dim;

    // Check dimensions
    bool is2D = (dim > 1);
    bool is3D = (dim > 2);

    // Compute H_i from D^i and B^i in GR
    zeltron_for("compute_Hfield", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        //--------------------------------------------------------------------------------//
        // Step 1: Load the metric elements
        //--------------------------------------------------------------------------------//
        
        auto m1 = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k), spin); // i    , j+1/2, k+1/2
        auto m2 = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k), spin); // i+1/2, j    , k+1/2
        auto m3 = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  , spin); // i+1/2, j+1/2, k

        //--------------------------------------------------------------------------------//
        // Step 2: Convert B^i to B_i: B_i = h_ij B^j
        //--------------------------------------------------------------------------------//
        // B_x = h_xx * B^x + h_xy * B^y + h_xz * B^z

        // h_xx * B^x
        double hxx_Bx = m1.hxx * Bx(i,j,k);

        // h_xy * B^y
        double hxy_By = m1.hxy * (       shBy(i,j  ,k) * By(i,j  ,k) +        shBy(i-1,j  ,k) * By(i-1,j  ,k) +
                                  is2D * shBy(i,j+1,k) * By(i,j+1,k) + is2D * shBy(i-1,j+1,k) * By(i-1,j+1,k)) /
                                 (shBy(i,j,k) + shBy(i-1,j,k) + is2D * shBy(i,j+1,k) + is2D * shBy(i-1,j+1,k));
                               
        // h_xz * B^z
        double hxz_Bz = m1.hxz * (       shBz(i,j,k  ) * Bz(i,j,k  ) +        shBz(i-1,j,k  ) * Bz(i-1,j,k  ) +
                                  is3D * shBz(i,j,k+1) * Bz(i,j,k+1) + is3D * shBz(i-1,j,k+1) * Bz(i-1,j,k+1)) /
                                 (shBz(i,j,k) + shBz(i-1,j,k) + is3D * shBz(i,j,k+1) + is3D * shBz(i-1,j,k+1));

        // B_x at i, j+1/2, k+1/2
        double Bx_cov = hxx_Bx + hxy_By + hxz_Bz;

        //--------------------------------------------------------------------------------//
        // B_y = h_xy * B^x + h_yy * B^y + h_yz * B^z
        
        // h_xy * B^x
        double hxy_Bx = m2.hxy * (shBx(i  ,j,k) * Bx(i  ,j,k) + is2D * shBx(i  ,j-1,k) * Bx(i  ,j-1,k) +
                                  shBx(i+1,j,k) * Bx(i+1,j,k) + is2D * shBx(i+1,j-1,k) * Bx(i+1,j-1,k)) /
                                 (shBx(i,j,k) + is2D * shBx(i,j-1,k) + shBx(i+1,j,k) + is2D * shBx(i+1,j-1,k));

        // h_yy * B^y
        double hyy_By = m2.hyy * By(i,j,k);

        // h_yz * B^z
        double hyz_Bz = m2.hyz * (       shBz(i,j,k  ) * Bz(i,j,k  ) + is2D * shBz(i,j-1,k  ) * Bz(i,j-1,k  ) +
                                  is3D * shBz(i,j,k+1) * Bz(i,j,k+1) + is3D * shBz(i,j-1,k+1) * Bz(i,j-1,k+1)) /
                                 (shBz(i,j,k) + is2D * shBz(i,j-1,k) + is3D * shBz(i,j,k+1) + is3D * shBz(i,j-1,k+1));

        // B_y at i+1/2, j, k+1/2
        double By_cov = hxy_Bx + hyy_By + hyz_Bz;

        //--------------------------------------------------------------------------------//
        // B_z = h_xz * B^x + h_yz * B^y + h_zz * B^z
        
        // h_xz * B^x
        double hxz_Bx = m3.hxz * (shBx(i  ,j,k) * Bx(i  ,j,k) + is3D * shBx(i  ,j,k-1) * Bx(i  ,j,k-1) +
                                  shBx(i+1,j,k) * Bx(i+1,j,k) + is3D * shBx(i+1,j,k-1) * Bx(i+1,j,k-1)) /
                                 (shBx(i,j,k) + is3D * shBx(i,j,k-1) + shBx(i+1,j,k) + is3D * shBx(i+1,j,k-1));

        // h_yz * B^y
        double hyz_By = m3.hyz * (       shBy(i,j  ,k) * By(i,j  ,k) + is3D * shBy(i,j  ,k-1) * By(i,j  ,k-1) +
                                  is2D * shBy(i,j+1,k) * By(i,j+1,k) + is3D * shBy(i,j+1,k-1) * By(i,j+1,k-1)) /
                                 (shBy(i,j,k) + is3D * shBy(i,j,k-1) + is2D * shBy(i,j+1,k) + is3D * shBy(i,j+1,k-1));

        // h_zz * B^z
        double hzz_Bz = m3.hzz * Bz(i,j,k);

        // B_z at i+1/2, j+1/2, k
        double Bz_cov = hxz_Bx + hyz_By + hzz_Bz;

        //--------------------------------------------------------------------------------//
        // Step 3: H_i = alpha * B_i - (beta×D)_i
        //--------------------------------------------------------------------------------//

        // H_x = alpha * B_x - sqrt(h) * (beta^y D^z - beta^z D^y)
        double betay_Dz = m1.beta_y * (shDz(i,j,k) * Dz(i,j,k) + is2D * shDz(i,j+1,k) * Dz(i,j+1,k)) /
                                      (shDz(i,j,k) + is2D * shDz(i,j+1,k));

        double betaz_Dy = m1.beta_z * (shDy(i,j,k) * Dy(i,j,k) + is3D * shDy(i,j,k+1) * Dy(i,j,k+1)) /
                                      (shDy(i,j,k) + is3D * shDy(i,j,k+1));

        m_Hx(i,j,k) = m1.alpha * Bx_cov - m1.sqrt_h * (betay_Dz - betaz_Dy);

        // H_y = alpha * B_y - sqrt(h) * (beta^z D^x - beta^x D^z)
        double betaz_Dx = m2.beta_z * (shDx(i,j,k) * Dx(i,j,k) + is3D * shDx(i,j,k+1) * Dx(i,j,k+1)) /
                                      (shDx(i,j,k) + is3D * shDx(i,j,k+1));

        double betax_Dz = m2.beta_x * (shDz(i,j,k) * Dz(i,j,k) + shDz(i+1,j,k) * Dz(i+1,j,k)) /
                                      (shDz(i,j,k) + shDz(i+1,j,k));

        m_Hy(i,j,k) = m2.alpha * By_cov - m2.sqrt_h * (betaz_Dx - betax_Dz);

        // H_z = alpha * B_z - sqrt(h) * (beta^x D^y - beta^y D^x)
        double betax_Dy = m3.beta_x * (shDy(i,j,k) * Dy(i,j,k) + shDy(i+1,j,k) * Dy(i+1,j,k)) /
                                      (shDy(i,j,k) + shDy(i+1,j,k));

        double betay_Dx = m3.beta_y * (shDx(i,j,k) * Dx(i,j,k) + is2D * shDx(i,j+1,k) * Dx(i,j+1,k)) /
                                      (shDx(i,j,k) + is2D * shDx(i,j+1,k));

        m_Hz(i,j,k) = m3.alpha * Bz_cov - m3.sqrt_h * (betax_Dy - betay_Dx);

    });

    #ifdef WITH_MPI
    // Apply MPI communications
    m_mpi->fields(this->m_Hx);
    m_mpi->fields(this->m_Hy);
    m_mpi->fields(this->m_Hz);
    #endif

    // Apply standard boundary conditions
    this->boundariesB(this->m_Hx, this->m_Hy, this->m_Hz, setup);

}

//************************************************************************************//
// Compute the divergence of the fields
//************************************************************************************//
void Fields_gr::divergence()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Load D^i and B^i
    auto Dx = this->m_Dx;
    auto Dy = this->m_Dy;
    auto Dz = this->m_Dz;
    auto Bx = this->m_Bx;
    auto By = this->m_By;
    auto Bz = this->m_Bz;

    // Call and use E and H fields as local buffers for computing the divergences
    auto Dx_temp = this->m_Ex;
    auto Dy_temp = this->m_Ey;
    auto Dz_temp = this->m_Ez;
    auto Bx_temp = this->m_Hx;
    auto By_temp = this->m_Hy;
    auto Bz_temp = this->m_Hz;

    // Simulation dimension
    auto dim = m_mpi->dim;

    // divD, divB
    auto divD = this->divD;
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

    // First compute sqrt(h)*D^i and sqrt(h)*B^i
    zeltron_for("compute_sqrt_h_D_B", 0, m_mpi->size_x, 0, m_mpi->size_y, 0, m_mpi->size_z, KOKKOS_LAMBDA(int i, int j, int k) {

        // Get metric elements
        const auto metric_Dx = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zgp(k)  , spin); // i+1/2, j    , k
        const auto metric_Dy = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zgp(k)  , spin); // i    , j+1/2, k
        const auto metric_Dz = Metric::get_metric_elements(coordinates, xgp(i)  , ygp(j)  , zyeep(k), spin); // i    , j    , k+1/2
        const auto metric_Bx = Metric::get_metric_elements(coordinates, xgp(i)  , yyeep(j), zyeep(k), spin); // i    , j+1/2, k+1/2
        const auto metric_By = Metric::get_metric_elements(coordinates, xyeep(i), ygp(j)  , zyeep(k), spin); // i+1/2, j    , k+1/2
        const auto metric_Bz = Metric::get_metric_elements(coordinates, xyeep(i), yyeep(j), zgp(k)  , spin); // i+1/2, j+1/2, k
            
        // sqrt(h)*D^i and sqrt(h)*B^i
        Dx_temp(i,j,k) = Dx(i,j,k) * metric_Dx.sqrt_h;
        Dy_temp(i,j,k) = Dy(i,j,k) * metric_Dy.sqrt_h;
        Dz_temp(i,j,k) = Dz(i,j,k) * metric_Dz.sqrt_h;
        Bx_temp(i,j,k) = Bx(i,j,k) * metric_Bx.sqrt_h;
        By_temp(i,j,k) = By(i,j,k) * metric_By.sqrt_h;
        Bz_temp(i,j,k) = Bz(i,j,k) * metric_Bz.sqrt_h;

    });

    // Initialize
    Kokkos::deep_copy(divD, 0.0);
    Kokkos::deep_copy(divB, 0.0);

    // Computes divD * sqrt(h)
    zeltron_for("compute_divD", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {

        double dDx_dx =             (Dx_temp(i,j,k) - Dx_temp(i-1,j,k)) / (xyeep(i) - xyeep(i-1));
        double dDy_dy = (dim > 1) ? (Dy_temp(i,j,k) - Dy_temp(i,j-1,k)) / (yyeep(j) - yyeep(j-1)) : 0.0;
        double dDz_dz = (dim > 2) ? (Dz_temp(i,j,k) - Dz_temp(i,j,k-1)) / (zyeep(k) - zyeep(k-1)) : 0.0;

        divD(i,j,k) = dDx_dx + dDy_dy + dDz_dz;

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
// Psi = int_0^y sqrt(h) B^x dy'
//************************************************************************************//

void Fields_gr::magnetic_flux_function()
{

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin
    double spin = params.spin;

    // Calling the field B^x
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

    auto j_min = m_mpi->j_min;
    auto j_max = m_mpi->j_max;

    // Compute the magnetic flux function: Psi(x,y) = int_0^y sqrt(h) B^x dy'
    // Sequential accumulation along j is required; parallelise over (i,k) only.
    zeltron_for("compute_flux_function", m_mpi->i_min, m_mpi->i_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int k) {
        for (int j = j_min; j < j_max; ++j) {
                
            // Get metric elements
            const auto metric = Metric::get_metric_elements(coordinates, xgp(i), yyeep(j-1), zyeep(k), spin); // i, j-1/2, k+1/2

            // Flux function
            flux_function(i,j,k) = flux_function(i,j-1,k) + metric.sqrt_h * Bx(i,j-1,k) * (ygp(j) - ygp(j-1));
        }
    });

    #ifdef WITH_MPI
        // Apply MPI communications to recover the full magnetic flux function

        // Extract the boundary values of the flux function
        auto j_last = m_mpi->j_max - 2;
        auto kmin   = m_mpi->k_min;
        auto local_boundary = ZeltronArray1D<double>("local_boundary", m_mpi->size_x);

        zeltron_for("extract_boundary", m_mpi->i_min, m_mpi->i_max, KOKKOS_LAMBDA(int i) {
            local_boundary(i) = flux_function(i, j_last, kmin);
        });

        // Gather all boundaries from all MPI processes
        auto all_boundaries = ZeltronArray2D<double>("all_boundaries", m_mpi->psize, m_mpi->size_x);
        MPI_Allgather(local_boundary.data(), m_mpi->size_x, MPI_DOUBLE, all_boundaries.data(), m_mpi->size_x, MPI_DOUBLE, MPI_COMM_WORLD);

        // Compute the offset for each MPI process
        auto coord_y = m_mpi->coords[1];
        auto prank   = m_mpi->prank;
        auto offset  = ZeltronArray1D<double>("offset", m_mpi->size_x);

        zeltron_for("compute_offset", m_mpi->i_min, m_mpi->i_max, KOKKOS_LAMBDA(int i) {
            double sum = 0.0;
            for (int iproc = prank - coord_y; iproc < prank; ++iproc) {
                sum += all_boundaries(iproc, i);
            }
            offset(i) = sum;
        });

        // Apply offset and compute the full magnetic flux function
        zeltron_for("accumulate_flux_global", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k) {
            flux_function(i,j,k) += offset(i);
        });

    #endif

}

//************************************************************************************//
// Destructor
//************************************************************************************//
Fields_gr::~Fields_gr()
{

}
