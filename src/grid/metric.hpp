//************************************************************************************//
// Zeltron++: A particle-in-cell code to explore relativistic plasma astrophysics
// Copyright (C) 2024 Benoit Cerutti (IPAG/CNRS) and contributors (see AUTHORS file)
// Licensed under CeCILL 2.1 License, see LICENSE for more information
//************************************************************************************//

/**
 * @file metric.hpp
 * @brief Functions to compute spatial metric elements and convert between coordinate systems.
 * @note You can add here your own coordinate systems and corresponding metric elements if needed
 */

#pragma once

namespace Metric 

{

enum class CoordSystem { Cartesian, Polar, Cylindrical, Spherical, Spherical_KS };

constexpr double small_offset = 1e-10; // Small offset to avoid division by zero on the axis

// Convert coordinate system from string to enum for usage in Kokkos kernels
// Note: string type cannot be used in Kokkos kernels
inline CoordSystem get_coordinates(const std::string& coordinates) {
    if (coordinates == "cartesian")    return CoordSystem::Cartesian;    // x, y, z
    if (coordinates == "polar")        return CoordSystem::Polar;        // R, phi (Z if needed)
    if (coordinates == "cylindrical")  return CoordSystem::Cylindrical;  // Z, R (phi if needed)
    if (coordinates == "spherical")    return CoordSystem::Spherical;    // r, theta, phi
    if (coordinates == "spherical_KS") return CoordSystem::Spherical_KS; // r, theta, phi (GR spherical Kerr-Schild coordinates)
    throw std::runtime_error("Unknown coordinate system: " + coordinates);
}   

//************************************************************************************//
/**
* @brief Compute and return metric elements for curvilinear coordinates
* @param coordinates : The coordinate system (CoordSystem enum)
* @param x, y, z : Coordinates where the metric elements are to be computed
* @param a : Optionnal black-hole spin parameter (default is 0)
* @return metric elements (lapse function, shift vector, spatial metric elements, and determinant of the spatial metric)
*/
//************************************************************************************//

// Metric elements in the 3+1 formalism and the ADM decomposition of the spacetime metric
struct Metric_elements {
    
    // Lapse function alpha (if GRPIC)
    double alpha; 

    // Shift vector component beta^i (if GRPIC)
    double beta_x; 
    double beta_y;
    double beta_z;

    // Spatial metric elements h_ij
    double hxx;
    double hyy;
    double hzz;
    double hxy;
    double hxz;
    double hyz;

    // Inverse spatial metric elements h^ij
    double hxx_inv;
    double hyy_inv;
    double hzz_inv;
    double hxy_inv;
    double hxz_inv;
    double hyz_inv;

    // Determinant of the spatial metric sqrt(det(h_ij))
    double sqrt_h;
    double sqrt_htilde; // sqrt_h / sin(theta) in spherical coordinates to avoid division by zero on the axis

};

KOKKOS_INLINE_FUNCTION
static Metric_elements get_metric_elements(CoordSystem coordinates, double x, double y, double z, double a = 0.0) {

    // Initialize metric elements with default values (for Cartesian coordinates in flat spacetime)
    Metric_elements metric{1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0};

    //************************************************************************************//
    // Cartesian (x,y,z)
    //************************************************************************************//
    if (coordinates == CoordSystem::Cartesian) {};
    
    //************************************************************************************//
    // Polar (x=R, y=phi, z=Z if needed)
    //************************************************************************************//
    if (coordinates == CoordSystem::Polar) {

        // h_phph = R^2*dphi^2
        metric.hyy = x * x;

        // h^phph = 1/R^2
        metric.hyy_inv = 1.0 / (x * x);
        
        // sqrt(h) = R
        metric.sqrt_h = x + small_offset;
        
    };

    //************************************************************************************//
    // Cylindrical (x=Z, y=R, z=phi if needed)
    //************************************************************************************//
    if (coordinates == CoordSystem::Cylindrical) {

        // h_phph = R^2*dphi^2
        metric.hzz = y * y; 

        // h^phph = 1/R^2
        metric.hzz_inv = 1.0 / (y * y);

        // sqrt(h) = R
        metric.sqrt_h = y + small_offset;
    
    }

    //************************************************************************************//
    // Spherical (x=r, y=theta, z=phi)
    //************************************************************************************//
    if (coordinates == CoordSystem::Spherical) {

        double r2     = x * x;            // r^2
        double sin_th2 = sin(y) * sin(y); // sin^2(theta)
        double sin_th_safe = sin(y + small_offset); // to avoid division by zero on the axis

        metric.hyy = r2;           // h_thth = r^2*dtheta^2
        metric.hzz = r2 * sin_th2; // h_phph = r^2*sin^2(theta)*dphi^2

        metric.hyy_inv = 1.0 / r2; // h^thth = 1/r^2
        metric.hzz_inv = 1.0 / (r2 * sin_th_safe * sin_th_safe); // h^phph = 1/(r^2*sin^2(theta))

        // sqrt(h) = r^2 * sin(theta)
        metric.sqrt_h = r2 * sin_th_safe;

    }

    //************************************************************************************//
    // GR Spherical Kerr-Schild (x=r, y=theta, z=phi)
    //************************************************************************************//
    if (coordinates == CoordSystem::Spherical_KS) {

        double r  = x;     // r
        double r2 = r * r; // r^2
        double a2 = a * a; // a^2
        double sin_th2 = sin(y) * sin(y); // sin^2(theta)
        double cos_th2 = cos(y) * cos(y); // cos^2(theta)
        double sin_th_safe = sin(y + small_offset); // to avoid division by zero on the axis

        double rho2   = r2 + a2 * cos_th2; // rho^2
        double zkerr  = 2.0 * r / rho2;    // z_kerr
        double delta  = r2 - 2.0 * r + a2; // delta
        double sigma2 = (r2 + a2) * (r2 + a2) - delta * a2 * sin_th2; // sigma^2

        // alpha
        metric.alpha = 1.0 / Kokkos::sqrt(1.0 + zkerr);

        // beta^r
        metric.beta_x = zkerr / (1.0 + zkerr);

        // h_ij
        metric.hxx = 1.0 + zkerr;                  // h_rr
        metric.hyy = rho2;                         // h_thth
        metric.hzz = sigma2 * sin_th2 / rho2;      // h_phph
        metric.hxz = - a * sin_th2 * (1.0 + zkerr); // h_rph

        // h^ij
        metric.hxx_inv = sigma2 / (rho2 * (rho2 + 2.0 * r));       // h^rr
        metric.hyy_inv = 1.0 / rho2;                               // h^thth
        metric.hzz_inv = 1.0 / (rho2 * sin_th_safe * sin_th_safe); // h^phph
        metric.hxz_inv = a / rho2;                                 // h^rph

        // sqrt(h) = rho2 * sin(theta) / alpha
        metric.sqrt_h = rho2 * sin_th_safe / metric.alpha;

        // sqrt_htilde = sqrt(h) / sin(theta)
        metric.sqrt_htilde = rho2 / metric.alpha;

    }

    return metric;

}

//************************************************************************************//
/**
* @brief Compute and return the tetrad and inverse tetrad
* @param coordinates : The coordinate system (CoordSystem enum)
* @param x, y, z : Coordinates where the tetrad elements are to be computed
* @param a : black-hole spin parameter (default is 0)
* @return tetrad and inverse tetrad elements (default is 0)
*/
//************************************************************************************//

// Tetrad elements in the 3+1 formalism and the ADM decomposition of the spacetime metric
struct Tetrad_elements {
    
    // Spatial tetrad e^coord_frame
    double e11 = 0.0;
    double e12 = 0.0;
    double e13 = 0.0;
    double e21 = 0.0;
    double e22 = 0.0;
    double e23 = 0.0;
    double e31 = 0.0;
    double e32 = 0.0;
    double e33 = 0.0;

    // Inverse spatial tetrad e_coord^frame
    double e11_inv = 0.0;
    double e12_inv = 0.0;
    double e13_inv = 0.0;
    double e21_inv = 0.0;
    double e22_inv = 0.0;
    double e23_inv = 0.0;
    double e31_inv = 0.0;
    double e32_inv = 0.0;
    double e33_inv = 0.0;

};

KOKKOS_INLINE_FUNCTION
static Tetrad_elements get_tetrad_elements(CoordSystem coordinates, double x, double y, double z, double a = 0.0) {

    // Initialize tetrad elements with default values
    Tetrad_elements tetrad;

    // Get metric elements
    const auto metric = get_metric_elements(coordinates, x, y, z, a);

    //************************************************************************************//
    // GR Spherical Kerr-Schild (x=r, y=theta, z=phi)
    // From Appendix C of Takahashi, MNRAS 382, 567 (2007)
    //************************************************************************************//
    if (coordinates == CoordSystem::Spherical_KS) {

        auto shxx_inv = Kokkos::sqrt(metric.hxx_inv);
        auto shyy     = Kokkos::sqrt(metric.hyy);
        auto shzz     = Kokkos::sqrt(metric.hzz);

        // tetrad
        tetrad.e11 = shxx_inv;
        tetrad.e22 = 1.0 / shyy;
        tetrad.e33 = 1.0 / shzz;
        tetrad.e31 = metric.hxz_inv / shxx_inv;

        // inverse tetrad
        tetrad.e11_inv = 1.0 / shxx_inv;
        tetrad.e22_inv = shyy;
        tetrad.e33_inv = shzz;
        tetrad.e13_inv = metric.hxz / shzz;

    }

    return tetrad;

}

//************************************************************************************//
/**
 * @brief Convert particle position from curvilinear to Cartesian coordinates
 * @param x, y, z : Particle position in curvilinear coordinates (input) and Cartesian coordinates (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void position_to_cartesian(double &x, double &y, double &z, CoordSystem coordinates)
{

    if (coordinates == CoordSystem::Cartesian) {
        // Do nothing
    }
    else if (coordinates == CoordSystem::Polar) {
        // From polar (R, phi, Z) to Cartesian (x, y, z)
        double R   = x;
        double phi = y;

        // Update the position in Cartesian coordinates
        x = R * cos(phi);
        y = R * sin(phi);
        // z = Z remains unchanged
    }
    else if (coordinates == CoordSystem::Cylindrical) {
        // From cylindrical (Z, R, phi) to Cartesian (x, y, z)
        double Z   = x;
        double R   = y;
        double phi = z;

        // Update the position in Cartesian coordinates
        x = R * cos(phi);
        y = R * sin(phi);
        z = Z;
    }
    else if (coordinates == CoordSystem::Spherical) {
        // From spherical (r, theta, phi) to Cartesian (x, y, z)
        double r     = x;
        double theta = y;
        double phi   = z;
        
        // Update the position in Cartesian coordinates
        x = r * sin(theta) * cos(phi);
        y = r * sin(theta) * sin(phi);
        z = r * cos(theta);
    }

}

//************************************************************************************//
/**
 * @brief Convert particle position from Cartesian to curvilinear coordinates
 * @param x, y, z : Particle position in Cartesian coordinates (input) and curvilinear coordinates (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void position_to_curvilinear(double &x, double &y, double &z, CoordSystem coordinates)
{

    if (coordinates == CoordSystem::Cartesian) {
        // Do nothing
    }
    else if (coordinates == CoordSystem::Polar) {
        // From Cartesian (x, y, z) to polar (R, phi, Z)
        double R   = sqrt(x * x + y * y);
        double phi = atan2(y, x);
            if (phi < 0.0) {
                phi += 2.0 * constants::pi; // Ensure phi is in the range [0, 2*pi]
            }

        // Update the position in polar coordinates
        x = R;
        y = phi;
        // z = Z remains unchanged
    }
    else if (coordinates == CoordSystem::Cylindrical) {
        // From Cartesian (x, y, z) to cylindrical (Z, R, phi)
        double Z   = z;
        double R   = sqrt(x * x + y * y);
        double phi = atan2(y, x);
            if (phi < 0.0) {
                phi += 2.0 * constants::pi; // Ensure phi is in the range [0, 2*pi]
            }

        // Update the position in cylindrical coordinates
        x = Z;
        y = R;
        z = phi;
    }
    else if (coordinates == CoordSystem::Spherical) {
        // From Cartesian (x, y, z) to spherical (r, theta, phi)
        double r     = sqrt(x * x + y * y + z * z);
        double theta = acos(z / r);
        double phi   = atan2(y, x);
            if (phi < 0.0) {
                phi += 2.0 * constants::pi; // Ensure phi is in the range [0, 2*pi]
            }

        // Update the position in spherical coordinates
        x = r;
        y = theta;
        z = phi;
    }

}

//************************************************************************************//
/**
 * @brief Convert vector components from curvilinear to Cartesian coordinates
 * @param x, y, z : Position in curvilinear coordinates
 * @param Vx, Vy, Vz : Vector components in curvilinear coordinates (input) and Cartesian coordinates (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void vector_to_cartesian(double x, double y, double z, double &Vx, double &Vy, double &Vz, CoordSystem coordinates)
{

    if (coordinates == CoordSystem::Cartesian) {
        // Do nothing
    }
    else if (coordinates == CoordSystem::Polar) {
        // From polar (VR, Vphi, VZ) to Cartesian (Vx, Vy, Vz)  [phi = y]
        double cos_phi = cos(y);
        double sin_phi = sin(y);

        // Compute the Cartesian components
        double Vx_cart =  Vx * cos_phi - Vy * sin_phi;
        double Vy_cart =  Vx * sin_phi + Vy * cos_phi;

        // Update the vector components in Cartesian coordinates
        Vx = Vx_cart;
        Vy = Vy_cart;
        // Vz = VZ remains unchanged
    }
    else if (coordinates == CoordSystem::Cylindrical) {
        // From cylindrical (VZ, VR, Vphi) to Cartesian (Vx, Vy, Vz)  [phi = z]
        double cos_phi = cos(z);
        double sin_phi = sin(z);

        // Compute the Cartesian components
        double Vx_cart = Vy * cos_phi - Vz * sin_phi; // VR*cos(phi) - Vphi*sin(phi)
        double Vy_cart = Vy * sin_phi + Vz * cos_phi; // VR*sin(phi) + Vphi*cos(phi)
        double Vz_cart = Vx;                          // VZ

        // Update the vector components in Cartesian coordinates
        Vx = Vx_cart;
        Vy = Vy_cart;
        Vz = Vz_cart;
    }
    else if (coordinates == CoordSystem::Spherical) {
        // From spherical (Vr, Vtheta, Vphi) to Cartesian (Vx, Vy, Vz)
        double sin_theta = sin(y); // sin(theta)
        double cos_theta = cos(y); // cos(theta)
        double sin_phi   = sin(z); // sin(phi)
        double cos_phi   = cos(z); // cos(phi)

        // Compute the Cartesian components
        double Vx_cart = Vx * sin_theta * cos_phi + Vy * cos_theta * cos_phi - Vz * sin_phi;
        double Vy_cart = Vx * sin_theta * sin_phi + Vy * cos_theta * sin_phi + Vz * cos_phi;
        double Vz_cart = Vx * cos_theta - Vy * sin_theta;

        // Update the vector components in Cartesian coordinates
        Vx = Vx_cart;
        Vy = Vy_cart;
        Vz = Vz_cart;
    }

}

//************************************************************************************//
/**
 * @brief Convert vector components from Cartesian to curvilinear coordinates
 * @param x, y, z : Position in curvilinear coordinates
 * @param Vx, Vy, Vz : Vector components in Cartesian coordinates (input) and curvilinear coordinates (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void vector_to_curvilinear(double x, double y, double z, double &Vx, double &Vy, double &Vz, CoordSystem coordinates)
{

    if (coordinates == CoordSystem::Cartesian) {
        // Do nothing
    }
    else if (coordinates == CoordSystem::Polar) {
        // From Cartesian (Vx, Vy, Vz) to polar (VR, Vphi, VZ)  [phi = y]
        double cos_phi = cos(y);
        double sin_phi = sin(y);

        // Compute the polar components
        double VR   =  Vx * cos_phi + Vy * sin_phi;
        double Vphi = -Vx * sin_phi + Vy * cos_phi;

        // Update the vector components
        Vx = VR;
        Vy = Vphi;
        // Vz = VZ remains unchanged
    }
    else if (coordinates == CoordSystem::Cylindrical) {
        // From Cartesian (Vx, Vy, Vz) to cylindrical (VZ, VR, Vphi)  [phi = z]
        double cos_phi = cos(z);
        double sin_phi = sin(z);

        // Compute the cylindrical components
        double VZ   = Vz;
        double VR   =  Vx * cos_phi + Vy * sin_phi;
        double Vphi = -Vx * sin_phi + Vy * cos_phi;

        // Update the vector components
        Vx = VZ;
        Vy = VR;
        Vz = Vphi;
    }
    else if (coordinates == CoordSystem::Spherical) {
        // From Cartesian (Vx, Vy, Vz) to spherical (Vr, Vtheta, Vphi)
        double cos_theta = cos(y); // cos(theta)
        double sin_theta = sin(y); // sin(theta)
        double cos_phi   = cos(z); // cos(phi)
        double sin_phi   = sin(z); // sin(phi)

        // Compute the spherical components
        double Vr     =  Vx * sin_theta * cos_phi + Vy * sin_theta * sin_phi + Vz * cos_theta;
        double Vtheta =  Vx * cos_theta * cos_phi + Vy * cos_theta * sin_phi - Vz * sin_theta;
        double Vphi   = -Vx * sin_phi + Vy * cos_phi;

        // Update the vector components
        Vx = Vr;
        Vy = Vtheta;
        Vz = Vphi;
    }

}

//************************************************************************************//
/**
 * @brief Remap particle and fields from curvilinear to Cartesian coordinates for the particle pusher
 * @param particle : Particle position and momentum in curvilinear coordinates (input) and Cartesian coordinates (output)
 * @param fields : Electromagnetic fields at the particle position in curvilinear coordinates (input) and Cartesian components (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void remap_to_cartesian(double *particle, double *fields, CoordSystem coordinates)
{

    // Convert the particle momentum from curvilinear to Cartesian coordinates
    vector_to_cartesian(particle[0], particle[1], particle[2], particle[3], particle[4], particle[5], coordinates);

    // Convert the fields from curvilinear to Cartesian coordinates
    vector_to_cartesian(particle[0], particle[1], particle[2], fields[0], fields[1], fields[2], coordinates); // E field
    vector_to_cartesian(particle[0], particle[1], particle[2], fields[3], fields[4], fields[5], coordinates); // B field

    // Convert the particle position from curvilinear to Cartesian coordinates
    position_to_cartesian(particle[0], particle[1], particle[2], coordinates);

}

//************************************************************************************//
/**
 * @brief Remap particle from Cartesian to curvilinear coordinates for the particle pusher
 * @param particle : Particle position and momentum in Cartesian coordinates (input) and curvilinear coordinates (output)
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void remap_to_curvilinear(double *particle, CoordSystem coordinates)
{

    // Convert the particle position from Cartesian to curvilinear coordinates
    position_to_curvilinear(particle[0], particle[1], particle[2], coordinates);

    // Convert the particle momentum from Cartesian to curvilinear coordinates
    vector_to_curvilinear(particle[0], particle[1], particle[2], particle[3], particle[4], particle[5], coordinates);

}

//************************************************************************************//
/**
 * @brief Convert 3-vector COVARIANT components V_i into coordinates-based components
 * @param x, y, z : Position
 * @param Vx, Vy, Vz : Vector components V_i (input) and coordinates-based components V_î (output)
 * @param a: Black hole spin
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void covariant_to_coordinates(double x, double y, double z, double &Vx, double &Vy, double &Vz, double a, CoordSystem coordinates)
{

    // Get the tetrad elements
    auto tetrad = get_tetrad_elements(coordinates, x, y, z, a);

    if (coordinates == CoordSystem::Spherical_KS) {
        
        // Define and compute coordinate-based components
        double Vxt = tetrad.e11 * Vx + tetrad.e31 * Vz;
        double Vyt = tetrad.e22 * Vy;
        double Vzt = tetrad.e33 * Vz;

        // Update the vector components V_i <- V_î
        Vx = Vxt;
        Vy = Vyt;
        Vz = Vzt;

    }

}

//************************************************************************************//
/**
 * @brief Convert 3-vector coordinate-based components into COVARIANT components
 * @param x, y, z : Position
 * @param Vx, Vy, Vz : Coordinate-based vector components V_î (input) and COVARIANT components V_i (output)
 * @param a: Black hole spin
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void coordinates_to_covariant(double x, double y, double z, double &Vx, double &Vy, double &Vz, double a, CoordSystem coordinates)
{

    // Get the tetrad elements
    auto tetrad = get_tetrad_elements(coordinates, x, y, z, a);

    if (coordinates == CoordSystem::Spherical_KS) {
        
        // Define and compute the covariant components
        double Vxt = tetrad.e11_inv * Vx + tetrad.e13_inv * Vz;
        double Vyt = tetrad.e22_inv * Vy;
        double Vzt = tetrad.e33_inv * Vz;

        // Update the vector components V_î <- V_i
        Vx = Vxt;
        Vy = Vyt;
        Vz = Vzt;

    }

}

//************************************************************************************//
/**
 * @brief Convert 3-vector CONTRAVARIANT components V^i into coordinate-based components
 * @param x, y, z : Position
 * @param Vx, Vy, Vz : Vector components V^i (input) and coordinate-based components V^î (output)
 * @param a: Black hole spin
 * @param coordinates : The coordinate system (CoordSystem enum)
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static void contravariant_to_coordinates(double x, double y, double z, double &Vx, double &Vy, double &Vz, double a, CoordSystem coordinates)
{

    // Get the tetrad elements
    auto tetrad = get_tetrad_elements(coordinates, x, y, z, a);

    if (coordinates == CoordSystem::Spherical_KS) {
        
        // Define and compute the coordinate-based components
        double Vxt = tetrad.e11_inv * Vx;
        double Vyt = tetrad.e22_inv * Vy;
        double Vzt = tetrad.e13_inv * Vx + tetrad.e33_inv * Vz;

        // Update the vector components V^i <- V^î
        Vx = Vxt;
        Vy = Vyt;
        Vz = Vzt;

    }

}

//************************************************************************************//
/**
 * @brief Compute the cell volume
 * 
 * @param coordinates : Coordinate system
 * @param xL, yL, zL : x(i)  , y(j)  , z(k)
 * @param xR, yR, zR : x(i+1), y(j+1), z(k+1)
 * @param dim : Simulation dimension
 * @param a : Black hole spin (default is 0)
 * @return double : Cell volume
 */
//************************************************************************************//
KOKKOS_INLINE_FUNCTION
static double cell_volume(CoordSystem coordinates,
                          double xL, double xR,
                          double yL, double yR,
                          double zL, double zR,
                          int dim, double a = 0.0)
{
    double xc = 0.5 * (xL + xR);
    double yc = 0.5 * (yL + yR);
    double zc = 0.5 * (zL + zR);
    const auto metric = get_metric_elements(coordinates, xc, yc, zc, a);
    double sqrt_h = metric.sqrt_h;
    double dx = xR - xL;
    double dy = (dim > 1) ? (yR - yL) : 1.0;
    double dz = (dim > 2) ? (zR - zL) : 1.0;
    return sqrt_h * dx * dy * dz;
}

} // end namespace Metric