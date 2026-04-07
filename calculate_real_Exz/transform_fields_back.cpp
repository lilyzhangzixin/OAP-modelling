// transform_fields_back.cpp
//
// In this Exz-real variant, we read Ex_real_all.bin and Ez_real_all.bin
// (real-valued fields in the lab O frame) and compute only the real
// Ex' component in the O'-frame basis, using
//
//   Ex' = cos θ * Ex  +  sin θ * Ez
//
// where θ is the same rotation angle used in produce_points_for_scan_3D.cpp.
// the full version is in the original transform_fields for all three complex fields

// Binary record layout for all files (28 bytes):
//   [int i_idx][int j_idx][int k_idx][int omega_idx][int t_idx][double value]
//
// Usage:
//   ./transform_fields_back            (reads from data/ and writes Ex_prime_all.bin)
//   ./transform_fields_back <data_dir> (optional: specify a different directory)

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include "Params.h"

// ─── Binary record helpers (real-valued) ─────────────────────────────────────

struct RecordReal {
    int    i_idx, j_idx, k_idx;
    int    omega_idx, t_idx;
    double val;   // real field value
};

static constexpr std::size_t RECORD_BYTES = 5 * sizeof(int) + sizeof(double); // 28

static bool read_record(std::ifstream& f, RecordReal& r) {
    if (!f.read(reinterpret_cast<char*>(&r.i_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.j_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.k_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.omega_idx),sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.t_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.val),      sizeof(double))) return false;
    return true;
}

static void write_record(std::ofstream& f, const RecordReal& r) {
    f.write(reinterpret_cast<const char*>(&r.i_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.j_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.k_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.omega_idx),sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.t_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.val),      sizeof(double));
}

// ─── Main ─────────────────────────────────────────────────────────────────────

int main(int argc, char** argv) {
    // Optional: let the user pass the data directory as a CLI argument
    std::string data_dir = "../data";
    if (argc >= 2) data_dir = argv[1];

    // ── Compute the rotation angle θ from physical parameters ────────────────
    Params params;
    const double d_OAD = params.d_OAD;
    const double f     = params.f_f;
    const double A     = d_OAD * d_OAD / (4.0 * f);
    const double theta = std::atan(d_OAD / (f - A));   // same as produce_points_for_scan_3D.cpp

    const double c_theta =  std::cos(theta);
    const double s_theta =  std::sin(theta);

    //  Ry(+θ)  —  inverse of the Ry(-θ) used in produce_points_for_scan_3D.cpp
    //
    //   Ex' =  cos θ * Ex  +  sin θ * Ez
    //   Ey' =  Ey
    //   Ez' = -sin θ * Ex  +  cos θ * Ez
    //
    // Because Ry(+θ) is real, it applies identically to Re and Im parts.

    std::cout << "Transform parameters:\n"
              << "  d_OAD = " << d_OAD << " m\n"
              << "  f     = " << f     << " m\n"
              << "  A     = " << A     << " m\n"
              << "  theta = " << theta << " rad (" << (theta * 180.0 / M_PI) << " deg)\n\n";

    // ── Open input files (real Ex and Ez) ────────────────────────────────────
    const std::string ex_in_path = data_dir + "/Ex_real_all.bin";
    const std::string ez_in_path = data_dir + "/Ez_real_all.bin";

    std::ifstream ex_in(ex_in_path, std::ios::binary);
    std::ifstream ez_in(ez_in_path, std::ios::binary);

    if (!ex_in) { std::cerr << "Error: cannot open " << ex_in_path << "\n"; return 1; }
    if (!ez_in) { std::cerr << "Error: cannot open " << ez_in_path << "\n"; return 1; }

    // ── Open output file for real Ex' ────────────────────────────────────────
    const std::string ex_out_path = data_dir + "/Ex_real_prime_all.bin";
    std::ofstream ex_out(ex_out_path, std::ios::binary);
    if (!ex_out) { std::cerr << "Error: cannot open " << ex_out_path << " for write\n"; return 1; }

    // ── Read, transform, write record-by-record ─────────────────────────────
    std::int64_t n_records = 0;
    std::int64_t n_mismatch = 0;
    RecordReal rx, rz;

    while (true) {
        bool ok_ex = read_record(ex_in, rx);
        bool ok_ez = read_record(ez_in, rz);

        if (!ok_ex || !ok_ez) {
            if (ok_ex != ok_ez) {
                std::cerr << "Warning: input files have different lengths! "
                          << "(Ex_ok=" << ok_ex << " Ez_ok=" << ok_ez << ")\n";
            }
            break;
        }

        // Sanity check: both files should have the same index tuple
        if (rx.i_idx     != rz.i_idx     ||
            rx.j_idx     != rz.j_idx     ||
            rx.k_idx     != rz.k_idx     ||
            rx.omega_idx != rz.omega_idx ||
            rx.t_idx     != rz.t_idx) {
            ++n_mismatch;
            if (n_mismatch <= 10) {
                std::cerr << "Warning: index mismatch at record " << n_records
                          << "  Ex=(" << rx.i_idx << "," << rx.j_idx << "," << rx.k_idx << "," << rx.omega_idx << "," << rx.t_idx << ")"
                          << "  Ez=(" << rz.i_idx << "," << rz.j_idx << "," << rz.k_idx << "," << rz.omega_idx << "," << rz.t_idx << ")\n";
            }
        }

        // Real Ex' = cos θ * Ex + sin θ * Ez
        RecordReal out_x = rx;  // copy index fields
        out_x.val = c_theta * rx.val + s_theta * rz.val;

        write_record(ex_out, out_x);

        ++n_records;

        if (n_records % 10000 == 0) {
            std::cout << "  Processed " << n_records << " records...\n";
            ex_out.flush();
        }
    }

    ex_out.flush();
    ex_in.close();  ez_in.close();
    ex_out.close();

    std::cout << "\nDone.\n"
              << "  Records processed : " << n_records << "\n"
              << "  Index mismatches  : " << n_mismatch << "\n"
              << "  Output file       : " << ex_out_path << "\n"
              << "  Bytes written     : " << (n_records * RECORD_BYTES) << " bytes\n";

    return (n_mismatch > 0) ? 2 : 0;
}
