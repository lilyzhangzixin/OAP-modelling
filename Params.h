#pragma once

struct Params {
    double d          = 1.0;
    double d_OAD      = 0.5;
    double xP         = 0.0;
    double yP         = 0.0;
    double zP         = 0.0;
    double f_f        = 1.5;
    double wavelength = 800e-9;
    double delta      = 0.0;
    double z0_prime   = 1.0;
    double A0         = 100.0;
    int    n          = 1;
    double sigma_x    = 1.0;
    double sigma_y    = 1.0;
    double t          = 0.0;         // default Time parameter (s)
    double OMEGA      = 0.0;         // default Angular frequency deviation from central frequency (rad/s)
    int    mpi_rank   = 0;           // MPI rank for verbose control
    bool   first_call = true;        // Flag for verbose-once behavior
};

