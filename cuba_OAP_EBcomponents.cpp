#include <iostream>
#include <cmath>
#include <complex>
#include <chrono>
#include "cuba.h"
#define _USE_MATH_DEFINES
#include <vector>
#include <string>
#include "integrals.h"
#include "Params.h"  

using C = std::complex<double>;
const C I(0.0, 1.0);


// Helper: compute common subexpressions and g components
static void compute_g(double x, double y,
                            const Params &p,
                            C &gEx,
                            C &gEy,
                            C &gEz,
                            double& gBx,
                            double& gBy,
                            double& gBz)
{
    const C I(0.0, 1.0);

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
    double k = 2.0 * M_PI / p.wavelength ;
    C term2 = 1.0 - 1.0 / (I * k * u);
    term2 /= (u * u);

    // common scalar: (x/(2f)*cos(delta) + y/(2f)*sin(delta))
    double term0 = ( x / (2.0 * p.f_f) * cosd + y / (2.0 * p.f_f) * sind );

    // g_Ex:
    double term1x = (1.0 / u) * cosd;                     
    double term3x = term0 * dx;                           
    gEx = term1x - term2 * term3x;

    // g_Ey:
    double term1y = (1.0 / u) * sind;                     
    double term3y = term0 * dy;                          
    gEy = term1y - term2 * term3y;

    // g_Ez:
    double term1z = (1.0 / u) * term0;                  
    double term3z = term0 * (dz);
    gEz = term1z - term2 * term3z;

    // g_B:
    gBx = - term0 * dy + sind * dz;  
    gBy = term0 * dx - cosd * dz;
    gBz = - sind * dx + cosd * dy;
}

// Cuba integrand: x[] in [0,1]^2 -> we map to polar (r,theta)
static int integrand_EB(const int *ndim, const double x[], const int *ncomp,
                    double f[], void *userdata)
{
    (void)ndim;
    // creating a pointer to params, subsequently passed to CUHRE as userdata
    // the cast changes the type of the pointer
    const Params *p = static_cast<const Params*>(userdata);

    const double u1 = x[0];
    const double u2 = x[1];
    const C I(0.0, 1.0);
    // mapping unit-square -> polar
    double R = p->d / 2.0;
    double r = R * u1;
    double theta = 2.0 * M_PI * u2;

    // cartesian coordinates (aperture center at (d_OAD, 0))
    double xp = p->d_OAD + r * std::cos(theta);
    double yp =      r * std::sin(theta);

    // compute complex g values for x,y,z
    C gEx, gEy, gEz;
    double gBx, gBy, gBz;
    compute_g(xp, yp, *p, gEx, gEy, gEz, gBx, gBy, gBz);

    // distance u
    double z = 1.0 / (4.0 * p->f_f) * (xp*xp + yp*yp);
    double u_dist = std::sqrt((xp - p->xP)*(xp - p->xP) + (yp - p->yP)*(yp - p->yP) + (z - p->zP)*(z - p->zP));
    
    // phase and envelope A
    // k includes omega (wavelength) dependence
    double c = 3.0e8;
    double k = 2.0 * M_PI / p->wavelength;
    double omega = k * c;
    double phase = k * (p->z0_prime + 1.0 / 4.0 / p->f_f * p->d_OAD * p->d_OAD - z + u_dist) - omega * p->t;
    // rectangular super-Gaussian
    double inside = std::pow(((xp - p->d_OAD) / p->sigma_x), p->n) + std::pow((yp / p->sigma_y), p->n);
    double A = p->A0 * std::exp(-0.5 * std::log(2) * inside);
    
    // Output complex integrands (no std::real applied)
    C common_factor_E = I * std::exp(I * phase) * A;
    C val_Ex = common_factor_E * gEx;
    C val_Ey = common_factor_E * gEy;
    C val_Ez = common_factor_E * gEz;
    
    // B fields
    C common_factor_B = common_factor_E * (1.0 - 1.0 / (I * k * u_dist)) / (u_dist * u_dist);
    C val_Bx = common_factor_B * gBx;
    C val_By = common_factor_B * gBy;
    C val_Bz = common_factor_B * gBz;

    // Jacobian: r * (R * 2*pi)
    double jacobian = r * (R * 2.0 * M_PI);

    // fill Cuba outputs (12 components: real and imag for each field)
    f[0]  = val_Ex.real() * jacobian;
    f[1]  = val_Ex.imag() * jacobian;
    f[2]  = val_Ey.real() * jacobian;
    f[3]  = val_Ey.imag() * jacobian;
    f[4]  = val_Ez.real() * jacobian;
    f[5]  = val_Ez.imag() * jacobian;
    f[6]  = val_Bx.real() * jacobian;
    f[7]  = val_Bx.imag() * jacobian;
    f[8]  = val_By.real() * jacobian;
    f[9]  = val_By.imag() * jacobian;
    f[10] = val_Bz.real() * jacobian;
    f[11] = val_Bz.imag() * jacobian;

    return 0;
}


std::array<std::complex<double>,6> computeEBIntegrals(Params& params) {
    int ndim = 2;
    int ncomp = 12;    // <- 12 components for 6 complex fields
    int nvec = 1;
    double epsrel = 1e-6, epsabs = 1e-6;
    
    // Verbose control: print details only once on rank 0
    int verbose = 0;
    if (params.mpi_rank == 0 && params.first_call) {
        verbose = 3;  // Full verbosity for first call on rank 0
        params.first_call = false;  // Disable for subsequent calls
    }
    
    int mineval = 0, maxeval = 500000, key = 0;
    double integral[12], error[12], prob[12];
    int neval = 0, fail = 0, nregions = 0;
    static bool printed_once = false;

    auto t0 = std::chrono::high_resolution_clock::now();

    Cuhre(ndim, ncomp, integrand_EB, &params, nvec,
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
    double c = 3.0e8;
    double omega = 2.0 * M_PI * c / wavelength;
    double t = params.t;
    const double pre_factor = 1.0 / wavelength;

    // Reconstruct 6 complex numbers from 12 real values
    // No spectral pre-factor needed (time-domain approach)
    std::array<std::complex<double>,6> integrals;
    for (int i = 0; i < 6; ++i) {
        C integral_complex(integral[2*i], integral[2*i + 1]);
        integrals[i] = integral_complex * pre_factor;
    }
    
    return integrals;
}