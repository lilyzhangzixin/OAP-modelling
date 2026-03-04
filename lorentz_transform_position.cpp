#include <cmath>
#include <array>
#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>

int main(int argc, char** argv){
    const std::string in_fname = "data/points.csv";
    const std::string out_fname = "data/points_transformed.csv";
    std::string matrix_fname;

    if (argv[1] == std::string("Forward")){
        matrix_fname = "data/lorentz_transform_matrix.txt";
        std::cout << "Applying forward Lorentz transform using matrix from " << matrix_fname << "\n";
    }
    else if (argv[1] == std::string("Inverse")){
        matrix_fname = "data/lorentz_transform_matrix_inverse.txt";
        std::cout << "Applying inverse Lorentz transform using matrix from " << matrix_fname << "\n";
    }else {
        matrix_fname = "void";
        std::cerr << "This is a program to apply Lorentz transform to the position vector. Please specify 'Forward' or 'Inverse' as the first argument.\n";
        return 1;
    }
    std::ifstream infile(in_fname);
    if (!infile) {
        std::cerr << "Rank 0: failed to open " << in_fname << "\n";
        return 1;
    }
    struct Point {
        double t, x, y, z;
        int h_idx, i_idx, j_idx, k_idx;
    };
    // Skip header line
    std::string line;
    std::getline(infile, line);

    // Read CSV format: t,h,i,j,k,x,y,z
    const double c = 299792458.0; // speed of light in m/s
    int h_idx, i_idx, j_idx, k_idx;
    double x, y, z, t;
    char comma;
    std::vector<Point> all_points;
    while (infile >> t >> comma >> h_idx >> comma >> i_idx >> comma >> j_idx >> comma >> k_idx >> comma >> x >> comma >> y >> comma >> z) {
        all_points.push_back(Point{t,x, y, z, h_idx, i_idx, j_idx, k_idx});
    }
    infile.close();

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

    // Apply the Lorentz transform to each point
    std::ofstream outfile(out_fname);
    if (!outfile) {
        std::cerr << "Failed to open output file " << out_fname << "\n";
        return 1;
    }
   outfile << std::fixed << std::setprecision(12);
    outfile << "t,h,i,j,k,x,y,z\n";
    for (const auto& p : all_points) {
        double new_t = (lorentz_matrix[0][0]*p.t*c + lorentz_matrix[0][1]*p.x + lorentz_matrix[0][2]*p.y + lorentz_matrix[0][3]*p.z) / c;
        double new_x = lorentz_matrix[1][0]*p.t*c + lorentz_matrix[1][1]*p.x + lorentz_matrix[1][2]*p.y + lorentz_matrix[1][3]*p.z;
        double new_y = lorentz_matrix[2][0]*p.t*c + lorentz_matrix[2][1]*p.x + lorentz_matrix[2][2]*p.y + lorentz_matrix[2][3]*p.z;
        double new_z = lorentz_matrix[3][0]*p.t*c + lorentz_matrix[3][1]*p.x + lorentz_matrix[3][2]*p.y + lorentz_matrix[3][3]*p.z;
        outfile << new_t << "," << p.h_idx << "," << p.i_idx << "," << p.j_idx << "," << p.k_idx << "," << new_x << "," << new_y << "," << new_z << "\n";
    }
    outfile.close();

    std::cout << "Lorentz transform applied to " << all_points.size() << " points and written to " << out_fname << "\n";

    return 0;
    
}