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
        const std::string matrix_fname = "data/lorentz_transform_matrix.txt";
    }
    else if (argv[1] == std::string("Inverse")){
        const std::string matrix_fname = "data/lorentz_transform_matrix_inverse.txt";
    }
    else {
        const std::string matrix_fname = " ";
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

    // Apply the Lorentz transform to each EM fields
    std::ofstream outfile(out_fname);
    if (!outfile) {
        std::cerr << "Failed to open output file " << out_fname << "\n";
        return 1;
    }
    // tbd
    outfile.close();

    std::cout << "Lorentz transform applied to " << all_points.size() << " points and written to " << out_fname << "\n";

    return 0;
    
}