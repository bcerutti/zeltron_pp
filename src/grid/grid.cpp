//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

#include "grid/grid.hpp"

using namespace constants;

//************************************************************************************//
// The constructor
//************************************************************************************//
Grid::Grid(const Mpi *mpi, Dump *dump) : m_mpi(mpi), m_dump(dump)
{

    // Initilize time interval
    this->dt = 0.0;

    // Initialize grid spacing
    this->dx = 0.0;
    this->dy = 0.0;
    this->dz = 0.0;

    // Allocate the GLOBAL simluation grids on the device (with one ghost cell on both ends)
    this->xg = ZeltronArray1D<double>("xg", params.NCX+3);
    this->yg = ZeltronArray1D<double>("yg", params.NCY+3);
    this->zg = ZeltronArray1D<double>("zg", params.NCZ+3);

    // Allocate the LOCAL nodal and Yee mesh on the device (with one ghost cell on both ends)
    this->xgp   = ZeltronArray1D<double>("xgp"  , m_mpi->size_x);
    this->ygp   = ZeltronArray1D<double>("ygp"  , m_mpi->size_y);
    this->zgp   = ZeltronArray1D<double>("zgp"  , m_mpi->size_z);
    this->xyeep = ZeltronArray1D<double>("xyeep", m_mpi->size_x);
    this->yyeep = ZeltronArray1D<double>("yyeep", m_mpi->size_y);
    this->zyeep = ZeltronArray1D<double>("zyeep", m_mpi->size_z);

    // Allocate the LOCAL nodal grids on the host (with one ghost cell on both ends)
    this->xgp_host = ZeltronHostArray1D<double>("xgp_host", m_mpi->size_x);
    this->ygp_host = ZeltronHostArray1D<double>("ygp_host", m_mpi->size_y);
    this->zgp_host = ZeltronHostArray1D<double>("zgp_host", m_mpi->size_z);

}

//************************************************************************************//
// Generate the grids (Global and local)
//************************************************************************************//
void Grid::generate()
{

    // Copy the parameters on the device
    auto dparams = params;

    // Get the coordinate system
    auto coordinates = Metric::get_coordinates(params.coordinates);

    // Get black hole spin (if GRPIC)
    double spin = (params.simulation == "GRPIC") ? params.spin : 0.0;

    // Get grid types
    auto grid_type_x = Spacing::get_grid_type(params.grid_x);
    auto grid_type_y = Spacing::get_grid_type(params.grid_y);
    auto grid_type_z = Spacing::get_grid_type(params.grid_z);

    // Simulation dimension
    int dim = m_mpi->dim;

    // Calling the arrays
    auto xg    = this->xg;
    auto yg    = this->yg;
    auto zg    = this->zg;
    auto xgp   = this->xgp;
    auto ygp   = this->ygp;
    auto zgp   = this->zgp;
    auto xyeep = this->xyeep;
    auto yyeep = this->yyeep;
    auto zyeep = this->zyeep;

    // Computing the grid spacing
    this->dx =             Spacing::length(params.xmin, params.xmax, params.NCX, grid_type_x);
    this->dy = (dim > 1) ? Spacing::length(params.ymin, params.ymax, params.NCY, grid_type_y) : 1.0;
    this->dz = (dim > 2) ? Spacing::length(params.zmin, params.zmax, params.NCZ, grid_type_z) : 1.0;

    auto dx = this->dx;
    auto dy = this->dy;
    auto dz = this->dz;
    
    // ------------------------------------------------------------------//
    // Generate the GLOBAL nodal grid
    // ------------------------------------------------------------------//
    // X-grid
    zeltron_for("genX", 0, params.NCX+3, KOKKOS_LAMBDA(int i) {
        xg(i) = Spacing::position(dparams.xmin, i - 1.0, dx, grid_type_x);
    });

    // Y-grid
    zeltron_for("genY", 0, params.NCY+3, KOKKOS_LAMBDA(int j) {
        yg(j) = Spacing::position(dparams.ymin, j - 1.0, dy, grid_type_y);
    });

    // Z-grid
    zeltron_for("genZ", 0, params.NCZ+3, KOKKOS_LAMBDA(int k) {
        zg(k) = Spacing::position(dparams.zmin, k - 1.0, dz, grid_type_z);
    });

    // Dump to disk
    m_dump->grid(xg, "x", params.SUBX, true);

    if (dim >= 2) {
    m_dump->grid(yg, "y", params.SUBY, true);
    }

    if (dim == 3) {
    m_dump->grid(zg, "z", params.SUBZ, true);
    }

    // ------------------------------------------------------------------//
    // Generate the LOCAL nodal and Yee grids
    // ------------------------------------------------------------------//
    // Spatial boundaries per MPI process
    #ifdef WITH_MPI
    double xminp = Spacing::position(params.xmin, m_mpi->coords[0] * m_mpi->NCXp, dx, grid_type_x);
    double yminp = Spacing::position(params.ymin, m_mpi->coords[1] * m_mpi->NCYp, dy, grid_type_y);
    double zminp = Spacing::position(params.zmin, m_mpi->coords[2] * m_mpi->NCZp, dz, grid_type_z);
    #else
    double xminp = params.xmin;
    double yminp = params.ymin;
    double zminp = params.zmin;
    #endif

    // X-grid
    zeltron_for("genXp", 0, m_mpi->size_x, KOKKOS_LAMBDA(int i) {
        xgp(i)   = Spacing::position(xminp, i - 1.0, dx, grid_type_x); // Nodal
        xyeep(i) = Spacing::position(xminp, i - 0.5, dx, grid_type_x); // Yee
    });

    // Y-grid
    zeltron_for("genYp", 0, m_mpi->size_y, KOKKOS_LAMBDA(int j) {
        ygp(j)   = Spacing::position(yminp, j - 1.0, dy, grid_type_y); // Nodal
        yyeep(j) = Spacing::position(yminp, j - 0.5, dy, grid_type_y); // Yee
    });

    // Z-grid
    zeltron_for("genZp", 0, m_mpi->size_z, KOKKOS_LAMBDA(int k) {
        zgp(k)   = Spacing::position(zminp, k - 1.0, dz, grid_type_z); // Nodal
        zyeep(k) = Spacing::position(zminp, k - 0.5, dz, grid_type_z); // Yee
    });

    // Copy the LOCAL nodal grids to the host
    Kokkos::deep_copy(this->xgp_host, xgp);
    Kokkos::deep_copy(this->ygp_host, ygp);
    Kokkos::deep_copy(this->zgp_host, zgp);

    // ------------------------------------------------------------------//
    // Compute the minimum time step based on the CFL condition
    // ------------------------------------------------------------------//
    // Compute first the MPI-domain minimum
    double dt_subdomain = 0.0;

    zeltron_reduce("compute_local_dt", m_mpi->i_min, m_mpi->i_max, m_mpi->j_min, m_mpi->j_max, m_mpi->k_min, m_mpi->k_max, KOKKOS_LAMBDA(int i, int j, int k, double& local_dt) {

        // Load and compute metric elements
        double dx_loc = xgp(i+1) - xgp(i);
        double dy_loc = ygp(j+1) - ygp(j);
        double dz_loc = zgp(k+1) - zgp(k);
        
        // Get metric elements
        const auto metric = Metric::get_metric_elements(coordinates, xgp(i), ygp(j), zgp(k), spin);

        // h^ij/dx_i*dx_j
        double hxx_dx2  = metric.hxx_inv / (dx_loc * dx_loc);
        double hyy_dy2  = metric.hyy_inv / (dy_loc * dy_loc);
        double hzz_dz2  = metric.hzz_inv / (dz_loc * dz_loc);
        double hxy_dxdy = metric.hxy_inv / (dx_loc * dy_loc);
        double hxz_dxdz = metric.hxz_inv / (dx_loc * dz_loc);
        double hyz_dydz = metric.hyz_inv / (dy_loc * dz_loc);

        // beta^i/dx_i
        double betax_dx = metric.beta_x / dx_loc;
        double betay_dy = metric.beta_y / dy_loc;
        double betaz_dz = metric.beta_z / dz_loc;

        // CFL dt = 1 / ( alpha * c * sqrt(h^ij/dx_i*dx_j) + c * beta^i/dx_i )
        double local_dt_candidate = 1.0 / (metric.alpha * c * Kokkos::sqrt( hxx_dx2 + 
                                                                (dim > 1) * (hyy_dy2 + 2.0 * hxy_dxdy) +
                                                                (dim > 2) * (hzz_dz2 + 2.0 * (hxz_dxdz + hyz_dydz)) )
                                                        + c * ( betax_dx + (dim > 1) * betay_dy + (dim > 2) * betaz_dz ) );

        if (local_dt_candidate < local_dt) local_dt = local_dt_candidate;

    }, Kokkos::Min<double>(dt_subdomain));

    // Then compute the global minimum across MPI domains
    double dt_global = 0.0;

    #ifdef WITH_MPI
    MPI_Allreduce(&dt_subdomain, &dt_global, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
    #else
    dt_global = dt_subdomain;
    #endif

    // Global simulation time step
    this->dt = params.cfl * dt_global;

    // Dump time step value to disk
    if (m_mpi->prank == 0)
    {
        std::ofstream dump_dt("./data/dt.dat");
        dump_dt << this->dt << std::endl;
        dump_dt.close();
    }

}

//************************************************************************************//
// Accessor of the time interval
//************************************************************************************//
double Grid::get_dt() const
{
    return this->dt;
}

//************************************************************************************//
// Accessor of the grid spacing
//************************************************************************************//
double Grid::get_dx() const
{
    return this->dx;
}   

double Grid::get_dy() const
{
    return this->dy;
}

double Grid::get_dz() const
{
    return this->dz;
}

//************************************************************************************//
// The destructor
//************************************************************************************//
Grid::~Grid()
{

}