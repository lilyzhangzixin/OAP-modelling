#include <iostream>
#include <cmath>
#include <complex>
#include <chrono>
#include <array>
#include "cuba.h"
#define _USE_MATH_DEFINES
#include <vector>
#include <string>
#include "integrals.h"
#include "Params.h"  

using C = std::complex<double>;
const C I(0.0, 1.0);


// Helper: compute gEx and gEz (no Ey/B components needed)
static void compute_g(double x, double y,
                        const Params &p,
                        C &gEx,
                        C &gEz)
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

    // g_Ez:
    double term1z = (1.0 / u) * term0;                  
    double term3z = term0 * (dz);
    gEz = term1z - term2 * term3z;
}

// Cuba integrand for Ex and Ez: x[] in [0,1]^2 -> we map to polar (r,theta)
static int integrand_ExEzReal(const int *ndim, const double x[], const int *ncomp,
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

    // compute complex g value for Ex and Ez
    C gEx, gEz;
    compute_g(xp, yp, *p, gEx, gEz);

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

    // Real Ex and Ez integrands
    C common_factor_E =  I * std::exp(I * phase) * A;
    C val_Ex_complex = common_factor_E * gEx;
    C val_Ez_complex = common_factor_E * gEz;

    double val_Ex = val_Ex_complex.real();
    double val_Ez = val_Ez_complex.real();

    // Jacobian: r * (R * 2*pi)
    double jacobian = r * (R * 2.0 * M_PI);

    // We return only the real parts of Ex and Ez to Cuba
    f[0] = val_Ex * jacobian; 
    f[1] = val_Ez * jacobian; 
    return 0;
}

// Integrate Ex and Ez and return their real parts in time domain
std::array<double, 2> computeExEzRealIntegral(Params& params) {
    int ndim = 2;
    int ncomp = 2;    // real of Ex and Ez
    int nvec = 1;
    double epsrel = 1e-6, epsabs = 1e-6;
    
    // Verbose control: print details only once on rank 0
    int verbose = 0;
    if (params.mpi_rank == 0 && params.first_call) {
        verbose = 3;  // Full verbosity for first call on rank 0
        params.first_call = false;  // Disable for subsequent calls
    }
    
    int mineval = 0, maxeval = 500000, key = 0;
    double integral[2], error[2], prob[2];
    int neval = 0, fail = 0, nregions = 0;
    static bool printed_once = false;

    auto t0 = std::chrono::high_resolution_clock::now();

    Cuhre(ndim, ncomp, integrand_ExEzReal, &params, nvec,
          epsrel, epsabs, verbose,
          mineval, maxeval, key, nullptr, nullptr,
          &nregions, &neval, &fail,
          integral, error, prob);

    auto t1 = std::chrono::high_resolution_clock::now();
    double dt = std::chrono::duration<double>(t1 - t0).count();
    if (!printed_once && params.mpi_rank == 0) {
        printed_once = true;
        std::cout << "[ExEz_real] Cuhre time: " << dt
                  << " s, neval=" << neval
                  << ", nregions=" << nregions
                  << ", fail=" << fail
                  << ", error=" << error[0]
                  << std::endl;
    }

    double wavelength = params.wavelength;
    const double pre_factor = 1.0 / wavelength;

    double Ex_real = integral[0] * pre_factor;
    double Ez_real = integral[1] * pre_factor;

    return {Ex_real, Ez_real};
}