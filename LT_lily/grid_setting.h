#pragma once

namespace grid_settings{
    constexpr double x_min = -1.5e-6;
    constexpr double x_max = 1.5e-6;
    constexpr int Nx       = 50;
    
    constexpr double y_min = -1.5e-6;
    constexpr double y_max = 1.5e-6;
    constexpr int Ny       = 50;
    
    constexpr double z_min = 0.0;
    constexpr double z_max = 0.0;
    constexpr int Nz       = 1;
    
    // Physical constants
    constexpr double c = 3.0e8;                    // Speed of light (m/s)
    constexpr double wavelength = 800e-9;          // Central wavelength (m)
    
    // Omega (frequency) grid parameters
    constexpr int N_omega = 5;                    // Number of omega points
    constexpr double delta_omega = 1.0e13;         // Angular frequency spacing (rad/s)  
    
    // Calculate omega grid bounds (centered on carrier frequency)
    constexpr double omega_center = 2.0 * M_PI * c / wavelength;
    constexpr double omega_min = omega_center - (N_omega - 1) / 2.0 * delta_omega;
    constexpr double omega_max = omega_center + (N_omega - 1) / 2.0 * delta_omega;
    
    // Time grid parameters
    constexpr double t_min = 0;             // Minimum time (s)  
    constexpr double t_max = 0;              // Maximum time (s)  
    constexpr int N_time = 1;                     // Number of time points  
    constexpr double d_time = (t_max - t_min) / (N_time > 1 ? N_time - 1 : 1);
}