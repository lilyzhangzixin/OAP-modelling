#include <cmath>
#include <array>
#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <string>
#include "Params.h"
#include "grid_setting.h"

using namespace grid_settings;

using Vec3 = std::array<double, 3>;
using Vec4 = std::array<double, 4>; // (t, x, y, z) in OAP frame

int main(int argc, char** argv){
    const std::string out_fname = "../data/points_transformed.csv";
    std::string matrix_fname;

    if (argc < 2) {
        std::cerr << "Usage: lorentz_transform_position Forward|Inverse\n";
        return 1;
    }

    std::system("mkdir -p data");

    if (argv[1] == std::string("Forward")){
        matrix_fname = "../data/lorentz_transform_matrix.txt";
        std::cout << "Applying forward Lorentz transform using matrix from " << matrix_fname << "\n";
    }
    else if (argv[1] == std::string("Inverse")){
        matrix_fname = "../data/lorentz_transform_matrix_inverse.txt";
        std::cout << "Applying inverse Lorentz transform using matrix from " << matrix_fname << "\n";
    }else {
        std::cerr << "This is a program to apply Lorentz transform to the position 4-vector. Please specify 'Forward' or 'Inverse' as the first argument.\n";
        return 1;
    }

    Params params;
    const double f = params.f_f;
    const double d_OAD = params.d_OAD;
    const double A = d_OAD * d_OAD / (4.0 * f);
    const double z_focal = std::sqrt(d_OAD * d_OAD + (A - f) * (A - f));

    const double x_step = (Nx > 1) ? (x_max - x_min) / (Nx - 1) : 0.0;
    const double y_step = (Ny > 1) ? (y_max - y_min) / (Ny - 1) : 0.0;
    const double z_step = (Nz > 1) ? (z_max - z_min) / (Nz - 1) : 0.0;

    // Time grid: t_min, t_max, N_time, d_time from grid_setting.h
    const double t_step = d_time;

    // We can stream directly to output; no need to store all points.

    // read the Lorentz transform matrix
    std::ifstream matrix_file(matrix_fname);
    if (!matrix_file) {
        std::cerr << "Failed to open " << matrix_fname << "\n";
        return 1;
    }
    std::array<std::array<double, 4>, 4> lorentz_matrix;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            matrix_file >> lorentz_matrix[i][j];
        }
    }
    matrix_file.close();

    const double c = 299792458.0; // speed of light in m/s

    // Apply the Lorentz transform to each point and write CSV
    std::ofstream outfile(out_fname);
    if (!outfile) {
        std::cerr << "Failed to open output file " << out_fname << "\n";
        return 1;
    }
    outfile << std::fixed << std::setprecision(12);
    outfile << "t_OAP,x_OAP,y_OAP,z_OAP,t_boosted,x_boosted,y_boosted,z_boosted\n";

    std::size_t count = 0;

    for (int it = 0; it < N_time; ++it) {
        const double t = t_min + it * t_step;

        for (int i = 0; i < Nx; ++i) {
            const double x = x_min + i * x_step;
            for (int j = 0; j < Ny; ++j) {
                const double y = y_min + j * y_step;
                for (int k = 0; k < Nz; ++k) {
                    const double z = z_focal + z_min + k * z_step;

                    // OAP-frame 4-vector (t, x, y, z)
                    const double ct = c * t;
                    const double new_ct = lorentz_matrix[0][0]*ct + lorentz_matrix[0][1]*x + lorentz_matrix[0][2]*y + lorentz_matrix[0][3]*z;
                    const double new_x  = lorentz_matrix[1][0]*ct + lorentz_matrix[1][1]*x + lorentz_matrix[1][2]*y + lorentz_matrix[1][3]*z;
                    const double new_y  = lorentz_matrix[2][0]*ct + lorentz_matrix[2][1]*x + lorentz_matrix[2][2]*y + lorentz_matrix[2][3]*z;
                    const double new_z  = lorentz_matrix[3][0]*ct + lorentz_matrix[3][1]*x + lorentz_matrix[3][2]*y + lorentz_matrix[3][3]*z;

                    const double new_t = new_ct / c;

                    outfile << t << "," << x << "," << y << "," << z << ","
                            << new_t << "," << new_x << "," << new_y << "," << new_z << "\n";

                    ++count;
                }
            }
        }
    }
    outfile.close();

    std::cout << "Lorentz transform applied to " << count << " points and written to " << out_fname << "\n";

    return 0;
    
}