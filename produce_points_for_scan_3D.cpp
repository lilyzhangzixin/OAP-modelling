#include <cmath>
#include <array>
#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include "Params.h"

// Outputting the position vector in Lab frame on a 3D grid with shape Nx * Ny * Nz
// i = x-index, j = y-index, k = z-index
// Output in csv format

namespace {
    constexpr double x_min = -1e-6;
    constexpr double x_max = 1e-6;
    constexpr int Nx       = 30;
    
    constexpr double y_min = -1e-6;
    constexpr double y_max = 1e-6;
    constexpr int Ny       = 30;
    
    constexpr double z_min = 0.0;
    constexpr double z_max = 0.0;
    constexpr int Nz       = 1;
}

using Vec3 = std::array<double,3>; // a vector

Vec3 Oprime_to_O(double d_OAD, double f, const Vec3& rp)
{
    
    // Convert coordinates from O' to O.
    double A = d_OAD * d_OAD / (4 * f);
    Vec3 t = {d_OAD, 0, A};
    double theta = std::atan(d_OAD / (f - A));
    double s = std::sin(-theta);
    double c = std::cos(-theta);
    double Ry[3][3] = {
        {c, 0.0, s},
        {0, 1.0, 0.0},
        {-s, 0.0, c}
    };
    Vec3 result = {0.0, 0.0, 0.0}; // vector with three rows initialised with 0
    for (int i = 0; i < 3; ++i){
        for (int j = 0; j < 3; ++j){
            result[i] += Ry[i][j] * rp[j];}
        result[i] += t[i];}
    return result;
    
}

int main(){
    std::system("mkdir -p data");
    Params params;
    double f = params.f_f;
    double d_OAD = params.d_OAD;
    const double A = d_OAD * d_OAD / (4 * f);
    const double z_focal = std::sqrt(d_OAD * d_OAD + (A - f) * (A - f));
    
    double x_step = (Nx > 1) ? (x_max - x_min) / (Nx - 1) : 0.0;
    double y_step = (Ny > 1) ? (y_max - y_min) / (Ny - 1) : 0.0;
    double z_step = (Nz > 1) ? (z_max - z_min) / (Nz - 1) : 0.0;

    // 3D grid storing a Vec3 for each (i,j,k)
    std::vector<std::vector<std::vector<Vec3>>> grid(Nx, std::vector<std::vector<Vec3>>(Ny, std::vector<Vec3>(Nz)));

    // Fill grid: here i indexes x, j indexes y, k indexes z
    std::ofstream csv("data/points.csv");
    csv << std::fixed << std::setprecision(12);
    csv << "t,h,i,j,k,x,y,z\n";

    for (int i = 0; i < Nx; ++i) {
        double x = x_min + i * x_step;
        for (int j = 0; j < Ny; ++j) {
            double y = y_min + j * y_step;
            for (int k = 0; k < Nz; ++k) {
                double z = z_focal + z_min + k * z_step;
                Vec3 rp = { x, y, z };
                const Vec3 &v = Oprime_to_O(d_OAD, f, rp);
                csv << 0 << ","<< 0 << "," << i << "," << j << "," << k << ","
                    << v[0] << "," << v[1] << "," << v[2] << "\n";
            }
        }
    }
    csv.close();
    std::cout << "Done.\n";
    
}