#include <iostream>
#include <cmath>
#include <complex>
#include <chrono>
#include "cuba.h"
#define _USE_MATH_DEFINES
#include <vector>
#include <string>
#include <fstream>
#include "integrals.h"
#include "Params.h"  

using C = std::complex<double>;
const C I(0.0, 1.0);


// Helper: compute gEx only (no Ey/Ez/B components needed)
static void compute_gEx(double x, double y,
                        const Params &p,
                        C &gEx)
{

    double dx = x - p.xP;
    double dy = y - p.yP;

    // precompute trig
    double cosd = std::cos(p.delta);
    double sind = std::sin(p.delta);

    // z and u
    double z = 1.0 / (4.0 * p.f_f) * (x*x + y*y);
    double dz = z - p.zP;
    
    double u = std::sqrt(dx*dx + dy*dy + (dz)*(dz));
    
    // term2: (1 - 1/(i*k*u)) / u^2
    // k includes omega dependence
    double c = 3.0e8;
    double k = 2.0 * M_PI / p.wavelength;
    C term2 = 1.0 - 1.0 / (I * k * u);
    term2 /= (u * u);

    // common scalar: (x/(2f)*cos(delta) + y/(2f)*sin(delta))
    double term0 = ( x / (2.0 * p.f_f) * cosd + y / (2.0 * p.f_f) * sind );

    // g_Ex:
    double term1x = (1.0 / u) * cosd;                     
    double term3x = term0 * dx;                           
    gEx = term1x - term2 * term3x;
}

// Cuba integrand for Ex only: x[] in [0,1]^2 -> we map to polar (r,theta)
static int integrand_ExReal2(const int *ndim, const double x[], const int *ncomp,
                            double f[], void *userdata)
{
    (void)ndim;
    // creating a pointer to params, subsequently passed to CUHRE as userdata
    // the cast changes the type of the pointer
    const Params *p = static_cast<const Params*>(userdata);

    const double u1 = x[0];
    const double u2 = x[1];

    // mapping unit-square -> polar
    double R = p->d / 2.0;
    double r = R * u1;
    double theta = 2.0 * M_PI * u2;

    // cartesian coordinates (aperture center at (d_OAD, 0))
    double xp = p->d_OAD + r * std::cos(theta);
    double yp =      r * std::sin(theta);

    // compute complex g value for Ex only
    C gEx;
    compute_gEx(xp, yp, *p, gEx);

    // distance u
    double z = 1.0 / (4.0 * p->f_f) * (xp*xp + yp*yp);
    double u_dist = std::sqrt((xp - p->xP)*(xp - p->xP) +
                              (yp - p->yP)*(yp - p->yP) +
                              (z  - p->zP)*(z  - p->zP));

    // phase and envelope A
    // k includes omega dependence
    double c = 3.0e8;
    double k = 2.0 * M_PI / p->wavelength;
    double omega = k * c;
    double phase = k * (p->z0_prime + 1.0 / 4.0 / p->f_f * p->d_OAD * p->d_OAD - z + u_dist) - omega * p->t;

    // rectangular super-Gaussian
    double inside = std::pow(((xp - p->d_OAD) / p->sigma_x), p->n) + std::pow((yp / p->sigma_y), p->n);
    double A = p->A0 * std::exp(-0.5 * std::log(2) * inside);

    // Real Ex integrand
    C common_factor_E =  I * std::exp(I * phase) * A;
    C val_Ex_complex = common_factor_E * gEx;
    double val_Ex = val_Ex_complex.real();

    // Jacobian: r * (R * 2*pi)
    double jacobian = r * (R * 2.0 * M_PI);

    // We return only the real part of Ex to Cuba
    f[0] = val_Ex * jacobian;

    return 0;
}

static int integrand_ExReal(const int *ndim, const double x[], const int *ncomp,
                            double f[], void *userdata)
{
    (void)ndim;
    // creating a pointer to params, subsequently passed to CUHRE as userdata
    // the cast changes the type of the pointer
    const Params *p = static_cast<const Params*>(userdata);

    const double u1 = x[0];
    const double u2 = x[1];

    // mapping unit-square -> polar
    double R = p->d / 2.0;
    double r = R * u1;
    double theta = 2.0 * M_PI * u2;

    // cartesian coordinates (aperture center at (d_OAD, 0))
    double xp = p->d_OAD + r * std::cos(theta);
    double yp =      r * std::sin(theta);

    // compute complex g value for Ex only
    C gEx;
    compute_gEx(xp, yp, *p, gEx);

    // distance u
    double z = 1.0 / (4.0 * p->f_f) * (xp*xp + yp*yp);
    double u_dist = std::sqrt((xp - p->xP)*(xp - p->xP) +
                              (yp - p->yP)*(yp - p->yP) +
                              (z  - p->zP)*(z  - p->zP));

    // phase and envelope A
    // k includes omega dependence
    double c = 3.0e8;
    double k = 2.0 * M_PI / p->wavelength;
    double omega = k * c;
    double phase = k * (p->z0_prime + 1.0 / 4.0 / p->f_f * p->d_OAD * p->d_OAD - z + u_dist) - omega * p->t;

    // rectangular super-Gaussian
    double inside = std::pow(((xp - p->d_OAD) / p->sigma_x), p->n) + std::pow((yp / p->sigma_y), p->n);
    double A = p->A0 * std::exp(-0.5 * std::log(2) * inside);

    // Real Ex integrand
    double val_Ex = (std::real(gEx) * std::sin(phase) + std::imag(gEx) * std::cos(phase)) * A;
    // Jacobian: r * (R * 2*pi)
    double jacobian = r * (R * 2.0 * M_PI);

    // We return only the real part of Ex to Cuba
    f[0] = val_Ex * jacobian;

    return 0;
}

int main() {
    // Compare the two Ex_real integrands using actual observation points
    // from points.csv. For a subset of points, we set (xP,yP,zP) in Params
    // and then sample a small grid of (u1,u2) in [0,1]^2.

    struct Point {
        int i_idx, j_idx, k_idx;
        double x, y, z;
    };

    std::ifstream infile("points.csv");
    if (!infile) {
        std::cerr << "Failed to open points.csv\n";
        return 1;
    }

    std::vector<Point> points;
    std::string header;
    std::getline(infile, header);  // skip header

    int i_idx, j_idx, k_idx;
    double x_coord, y_coord, z_coord;
    char comma;
    while (infile >> i_idx >> comma >> j_idx >> comma >> k_idx >> comma
                  >> x_coord >> comma >> y_coord >> comma >> z_coord) {
        points.push_back(Point{i_idx, j_idx, k_idx, x_coord, y_coord, z_coord});
    }

    if (points.empty()) {
        std::cerr << "No points read from points.csv\n";
        return 1;
    }

    // Open an output file to also record results
    std::ofstream outfile("compare_Ex_real_integrands_output.txt");
    if (!outfile) {
        std::cerr << "Failed to open compare_Ex_real_integrands_output.txt for writing\n";
        return 1;
    }

    std::cout << "Read " << points.size() << " points from points.csv\n";
    outfile << "Read " << points.size() << " points from points.csv\n";

    Params p;
    int ndim = 2;
    int ncomp = 1;
    double f1[1];
    double f2[1];

    const int N_u = 10;   // 10x10 = 100 (u1,u2) samples per point
    const int max_points_to_check = 5;  // limit to first few spatial points

    double global_max_abs_diff = 0.0;
    double global_max_rel_diff = 0.0;

    int n_points_used = std::min<int>(max_points_to_check, points.size());

    for (int p_idx = 0; p_idx < n_points_used; ++p_idx) {
        const Point &pt = points[p_idx];

        p.xP = pt.x;
        p.yP = pt.y;
        p.zP = pt.z;

        double max_abs_diff = 0.0;
        double max_rel_diff = 0.0;

        for (int iu = 0; iu < N_u; ++iu) {
            for (int ju = 0; ju < N_u; ++ju) {
                double x_u[2];
                x_u[0] = (iu + 0.5) / N_u;  // u1 in (0,1)
                x_u[1] = (ju + 0.5) / N_u;  // u2 in (0,1)

                integrand_ExReal(&ndim, x_u, &ncomp, f1, &p);
                integrand_ExReal2(&ndim, x_u, &ncomp, f2, &p);

                double v1 = f1[0];
                double v2 = f2[0];

                double abs_diff = std::abs(v1 - v2);
                double denom = std::max(std::max(std::abs(v1), std::abs(v2)), 1e-15);
                double rel_diff = abs_diff / denom;

                if (abs_diff > max_abs_diff) max_abs_diff = abs_diff;
                if (rel_diff > max_rel_diff) max_rel_diff = rel_diff;
            }
        }

        std::cout << "Point " << p_idx
              << " (i=" << pt.i_idx << ", j=" << pt.j_idx
              << ", k=" << pt.k_idx << ", xP=" << pt.x
              << ", yP=" << pt.y << ", zP=" << pt.z << ")"
              << ": max_abs_diff=" << max_abs_diff
              << ", max_rel_diff=" << max_rel_diff << "\n";

        outfile << "Point " << p_idx
             << " (i=" << pt.i_idx << ", j=" << pt.j_idx
             << ", k=" << pt.k_idx << ", xP=" << pt.x
             << ", yP=" << pt.y << ", zP=" << pt.z << ")"
             << ": max_abs_diff=" << max_abs_diff
             << ", max_rel_diff=" << max_rel_diff << "\n";

        if (max_abs_diff > global_max_abs_diff) global_max_abs_diff = max_abs_diff;
        if (max_rel_diff > global_max_rel_diff) global_max_rel_diff = max_rel_diff;
    }

    std::cout << "\nGlobal max_abs_diff = " << global_max_abs_diff
              << ", global max_rel_diff = " << global_max_rel_diff << "\n";

    outfile << "\nGlobal max_abs_diff = " << global_max_abs_diff
             << ", global max_rel_diff = " << global_max_rel_diff << "\n";

    return 0;
}