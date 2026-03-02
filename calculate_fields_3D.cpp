#include <mpi.h>
#include "integrals.h"
#include <array>
#include <iostream>
#include <chrono>
#include <cmath>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include "Params.h" 
#include <sstream> 
#include <cstdlib>
#include <cstdint> 

#define _USE_MATH_DEFINES

// Configuration namespace - all grid parameters
namespace {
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

struct Point {
    double t, x, y, z;        // spacetime coordinates
    int h_idx, i_idx, j_idx, k_idx;  // Grid indices from CSV, still 3-index as there is only one time point
};

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, ntasks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ntasks);
    MPI_Barrier(MPI_COMM_WORLD);

    auto t0 = std::chrono::high_resolution_clock::now();

    const std::string in_fname = "data/points_transformed.csv";

    std::vector<Point> my_points;
    std::int64_t total_points = 0;
    std::vector<int> counts_pts(ntasks, 0);
    std::vector<int> displs_pts(ntasks, 0);

    // Rank 0 reads the whole file and distributes points
    if (rank == 0) {
        std::ifstream infile(in_fname);
        if (!infile) {
            std::cerr << "Rank 0: failed to open " << in_fname << "\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        std::vector<Point> all_points;
        
        // Skip header line
        std::string line;
        std::getline(infile, line);
        
        // Read CSV format: t,h,i,j,k,x,y,z
        int h_idx, i_idx, j_idx, k_idx;
        double x, y, z, t;
        char comma;
        while (infile >> t >> comma >> h_idx >> comma >> i_idx >> comma >> j_idx >> comma >> k_idx >> comma >> x >> comma >> y >> comma >> z) {
            all_points.push_back(Point{t,x, y, z, h_idx, i_idx, j_idx, k_idx});
        }
        infile.close();

        total_points = static_cast<std::int64_t>(all_points.size());
        if (total_points == 0) {
            std::cerr << "Rank 0: no points read from " << in_fname << "\n";
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        std::cout << "Read " << total_points << " spatial points from " << in_fname << "\n";

        // Block distribution of points
        int base = static_cast<int>(total_points / ntasks);
        int rem  = static_cast<int>(total_points % ntasks);
        int offset = 0;
        for (int r = 0; r < ntasks; ++r) {
            int mycount = base + (r < rem ? 1 : 0);
            counts_pts[r] = mycount;
            displs_pts[r] = offset;
            offset += mycount;
        }

        // Flatten points: [t,x,y,z, t,x,y,z, ...]
        // now we consider the four vector as we need lorentz transform
        std::vector<double> flat_coords;
        flat_coords.reserve(total_points * 4);  // 4 elements per point: t, x, y, z
        for (auto &pt : all_points) {
            flat_coords.push_back(pt.t);
            flat_coords.push_back(pt.x);
            flat_coords.push_back(pt.y);
            flat_coords.push_back(pt.z);
        }

        // Flatten grid indices
        std::vector<int> flat_h_idx, flat_i_idx, flat_j_idx, flat_k_idx;
        flat_h_idx.reserve(total_points);
        flat_i_idx.reserve(total_points);
        flat_j_idx.reserve(total_points);
        flat_k_idx.reserve(total_points);
        for (auto &pt : all_points) {
            flat_h_idx.push_back(pt.h_idx);
            flat_i_idx.push_back(pt.i_idx);
            flat_j_idx.push_back(pt.j_idx);
            flat_k_idx.push_back(pt.k_idx);
        }

        // Build counts/displs for coordinates (in units of doubles)
        std::vector<int> counts_elems(ntasks), displs_elems(ntasks);
        for (int r = 0; r < ntasks; ++r) {
            counts_elems[r] = counts_pts[r] * 4;
            displs_elems[r] = displs_pts[r] * 4;
        }

        // Broadcast
        MPI_Bcast(&total_points, 1, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(counts_pts.data(), ntasks, MPI_INT, 0, MPI_COMM_WORLD);

        int my_count_pts = counts_pts[rank];
        std::vector<double> my_flat_coords(my_count_pts * 4);  // t,x,y,z for each point
        std::vector<int> my_h_idx(my_count_pts);
        std::vector<int> my_i_idx(my_count_pts);
        std::vector<int> my_j_idx(my_count_pts);
        std::vector<int> my_k_idx(my_count_pts);

        // Scatterv coordinates
        MPI_Scatterv(flat_coords.data(), counts_elems.data(), displs_elems.data(), MPI_DOUBLE,
                     my_flat_coords.data(), my_count_pts * 4, MPI_DOUBLE,
                     0, MPI_COMM_WORLD);

        // Scatterv grid indices
        MPI_Scatterv(flat_h_idx.data(), counts_pts.data(), displs_pts.data(), MPI_INT,
                     my_h_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(flat_i_idx.data(), counts_pts.data(), displs_pts.data(), MPI_INT,
                     my_i_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(flat_j_idx.data(), counts_pts.data(), displs_pts.data(), MPI_INT,
                     my_j_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(flat_k_idx.data(), counts_pts.data(), displs_pts.data(), MPI_INT,
                     my_k_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        // Reconstruct my_points
        my_points.reserve(my_count_pts);
        for (int i = 0; i < my_count_pts; ++i) {
            double tt = my_flat_coords[4*i + 0];
            double xx = my_flat_coords[4*i + 1];
            double yy = my_flat_coords[4*i + 2];
            double zz = my_flat_coords[4*i + 3];
            my_points.push_back(Point{tt, xx, yy, zz, my_h_idx[i], my_i_idx[i], my_j_idx[i], my_k_idx[i]});
        }

    } else {
        // Non-zero ranks: receive broadcasts and scatters
        MPI_Bcast(&total_points, 1, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(counts_pts.data(), ntasks, MPI_INT, 0, MPI_COMM_WORLD);

        int my_count_pts = counts_pts[rank];
        std::vector<double> my_flat_coords(my_count_pts * 4);  // t,x,y,z for each point
        std::vector<int> my_h_idx(my_count_pts);
        std::vector<int> my_i_idx(my_count_pts);
        std::vector<int> my_j_idx(my_count_pts);
        std::vector<int> my_k_idx(my_count_pts);

        // Scatterv receives
        MPI_Scatterv(nullptr, nullptr, nullptr, MPI_DOUBLE,
                     my_flat_coords.data(), my_count_pts * 4, MPI_DOUBLE,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(nullptr, nullptr, nullptr, MPI_INT,
                     my_h_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(nullptr, nullptr, nullptr, MPI_INT,
                     my_i_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(nullptr, nullptr, nullptr, MPI_INT,
                     my_j_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        MPI_Scatterv(nullptr, nullptr, nullptr, MPI_INT,
                     my_k_idx.data(), my_count_pts, MPI_INT,
                     0, MPI_COMM_WORLD);

        // Reconstruct my_points
        my_points.reserve(my_count_pts);
        for (int i = 0; i < my_count_pts; ++i) {
            double tt = my_flat_coords[4*i + 0];
            double xx = my_flat_coords[4*i + 1];
            double yy = my_flat_coords[4*i + 2];
            double zz = my_flat_coords[4*i + 3];
            my_points.push_back(Point{tt, xx, yy, zz, my_h_idx[i], my_i_idx[i], my_j_idx[i], my_k_idx[i]});
        }
    }

    auto t_after_dist = std::chrono::high_resolution_clock::now();

    // Generate omega and time grids
    // Keeping the time grid generation, but for now it will be only one point
    std::vector<double> omega_grid(N_omega);
    for (int w = 0; w < N_omega; ++w) {
        omega_grid[w] = omega_min + w * delta_omega;
    }

    std::vector<double> time_grid(N_time);
    for (int t_idx = 0; t_idx < N_time; ++t_idx) {
        time_grid[t_idx] = t_min + t_idx * d_time;
    }

    if (rank == 0) {
        std::cout << "Omega grid: " << N_omega << " points from " 
                  << omega_min << " to " << omega_max << " rad/s\n";
        std::cout << "Time grid: " << N_time << " points from " 
                  << t_min << " to " << t_max << " s\n";
        std::cout << "Total computations per rank: " << my_points.size() 
                  << " × " << N_time << " × " << N_omega << " = " 
                  << (my_points.size() * N_time * N_omega) << "\n";
    }

    // Open 6 binary output files (one per field component)
    const std::array<std::string,6> base_names = {"Ex", "Ey", "Ez", "Bx", "By", "Bz"};
    std::array<std::ofstream,6> out_files;
    int width = static_cast<int>(std::to_string(std::max(1, ntasks-1)).size());

    for (int k=0; k<6; ++k) {
        std::ostringstream oss;
        oss << "data/" << base_names[k] << ".rank"
        << std::setw(width) << std::setfill('0') << rank << ".bin";
        std::string fname = oss.str();
        out_files[k].open(fname, std::ios::binary | std::ios::out);
        if (!out_files[k]) {
            std::cerr << "Rank " << rank << ": failed to open " << fname << " for write\n";
            MPI_Abort(MPI_COMM_WORLD, 2);
        }
    }

    if (rank == 0) {
        std::cout << "Opened binary output files for each field component\n";
    }

    // Initialize Params with defaults (already set in Params.h)
    Params p;
    p.mpi_rank = rank;
    p.first_call = true;

    // Triple nested loop: spatial points → time (fixed) → omega
    std::size_t processed = 0;
    const std::complex<double> I(0.0, 1.0);

    for (std::size_t pt_idx = 0; pt_idx < my_points.size(); ++pt_idx) {
        const Point &pt = my_points[pt_idx];
        p.xP = pt.x;
        p.yP = pt.y;
        p.zP = pt.z;

        for (int t_idx = 0; t_idx < N_time; ++t_idx) {
            p.t = pt.t;  // need to change this part to read the t in csv file

            for (int w = 0; w < N_omega; ++w) {
                double omega_w = omega_grid[w];
                
                // Update OMEGA (deviation from center) and wavelength for this frequency
                p.OMEGA = omega_w - omega_center;
                p.wavelength = 2.0 * M_PI * c / omega_w;
                
                // Compute time-domain complex EB fields at this (x,y,z,t,ω)
                // Time is already included in the integral via phase = k*(...) - omega*t
                std::array<std::complex<double>,6> EB = computeEBIntegrals(p);
                
                // Write binary records: [i_idx][j_idx][k_idx][omega_idx][time_idx][real][imag]
                for (int k = 0; k < 6; ++k) {
                    out_files[k].write(reinterpret_cast<const char*>(&pt.i_idx), sizeof(int));
                    out_files[k].write(reinterpret_cast<const char*>(&pt.j_idx), sizeof(int));
                    out_files[k].write(reinterpret_cast<const char*>(&pt.k_idx), sizeof(int));
                    out_files[k].write(reinterpret_cast<const char*>(&w), sizeof(int));
                    out_files[k].write(reinterpret_cast<const char*>(&t_idx), sizeof(int));
                    
                    double real_part = EB[k].real();
                    double imag_part = EB[k].imag();
                    out_files[k].write(reinterpret_cast<const char*>(&real_part), sizeof(double));
                    out_files[k].write(reinterpret_cast<const char*>(&imag_part), sizeof(double));
                }
                
                ++processed;
                
                // Periodic flushing
                if (processed % 100 == 0) {
                    for (int k=0; k<6; ++k) out_files[k].flush();
                }
            }
        }

        // Progress reporting
        if (rank == 0 && (pt_idx + 1) % 10 == 0) {
            auto t_now = std::chrono::high_resolution_clock::now();
            std::chrono::duration<double> elapsed = t_now - t_after_dist;
            double comps_done = (pt_idx + 1) * N_time * N_omega;
            double rate = comps_done / elapsed.count();
            std::cout << "Rank 0: processed " << (pt_idx + 1) << "/" << my_points.size()
                      << " spatial points (" << comps_done 
                      << " computations, " << rate << " comps/s)\n";
        }
    }

    // Close output files
    for (int k=0; k<6; ++k) {
        out_files[k].close();
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> dist_time = t_after_dist - t0;
    std::chrono::duration<double> compute_time = t1 - t_after_dist;
    std::chrono::duration<double> total_time = t1 - t0;

    std::cerr << "Rank " << rank << "/" << ntasks
              << " processed " << my_points.size() << " spatial points × "
              << N_time << " times × " << N_omega << " omegas = "
              << processed << " computations. "
              << "dist(s)=" << dist_time.count()
              << " compute(s)=" << compute_time.count()
              << " total(s)=" << total_time.count()
              << "\n";

    if (rank == 0) {
        std::int64_t total_computations = total_points * N_time * N_omega;
        std::cout << "\n=== Summary ===\n";
        std::cout << "Total spatial points: " << total_points << "\n";
        std::cout << "Time points: " << N_time << ", Omega points: " << N_omega << "\n";
        std::cout << "Total computations: " << total_computations << "\n";
        std::cout << "Total elapsed time: " << total_time.count() << " s\n";
        std::cout << "Distribution time: " << dist_time.count() << " s\n";
        std::cout << "Computation time: " << compute_time.count() << " s\n";
        
        double time_per_calc = compute_time.count() / total_computations;
        double rate = total_computations / compute_time.count();
        std::cout << "Average time per computation: " << (time_per_calc * 1000.0) << " ms\n";
        std::cout << "Computation rate: " << rate << " computations/s\n";
        
        // Estimate output file sizes
        std::int64_t records_per_file = total_computations;
        std::int64_t bytes_per_record = 4 + 4 + 4 + 4 + 4 + 8 + 8;  // 36 bytes (i,j,k,omega,time,real,imag)
        std::int64_t total_bytes_per_file = records_per_file * bytes_per_record;
        double mb_per_file = total_bytes_per_file / (1024.0 * 1024.0);
        std::cout << "Output: 6 files × " << mb_per_file << " MB = " 
                  << (6 * mb_per_file) << " MB total\n";
    }

    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();
    return 0;
}       