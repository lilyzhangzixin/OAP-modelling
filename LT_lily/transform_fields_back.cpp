// transform_fields_back.cpp
//
// Reads Ex_all.bin, Ey_all.bin, Ez_all.bin and Bx_all.bin, By_all.bin, Bz_all.bin
// produced by calculate_fields_3D + combine_files.sh and writes
// Ex_prime_all.bin, Ey_prime_all.bin, Ez_prime_all.bin and
// Bx_prime_all.bin, By_prime_all.bin, Bz_prime_all.bin, which are the field
// components expressed in the O'-frame basis.
//
// The O' → O coordinate transform in produce_points_for_scan_3D.cpp is:
//
//   r_O = Ry(-θ) * r_O'  +  t
//
// where  A = d_OAD² / (4f),  θ = atan(d_OAD / (f − A))
//
// Field vectors are axial vectors, so the same rotation applies but without the translation:
//
//   E_O' = Ry(+θ) * E_O
//   B_O' = Ry(+θ) * B_O
//
//          ⎡  cos θ   0   sin θ ⎤   ⎡ Ex ⎤
//        = ⎢    0     1     0   ⎥ · ⎢ Ey ⎥
//          ⎣ −sin θ   0   cos θ ⎦   ⎣ Ez ⎦
//
// Binary record layout (36 bytes, same as calculate_fields_3D.cpp):
//   [int i_idx][int j_idx][int k_idx][int omega_idx][int t_idx]
//   [double real][double imag]
//
// Usage:
//   ./transform_fields_back            (reads/writes from data/ sub-directory)
//   ./transform_fields_back <data_dir> (optional: specify a different directory)

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include "Params.h"

// ─── Binary record helpers ────────────────────────────────────────────────────

struct Record {
    int    i_idx, j_idx, k_idx;
    int    omega_idx, t_idx;
    double re, im;
};

static constexpr std::size_t RECORD_BYTES = 5 * sizeof(int) + 2 * sizeof(double); // 36

static bool read_record(std::ifstream& f, Record& r) {
    if (!f.read(reinterpret_cast<char*>(&r.i_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.j_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.k_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.omega_idx),sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.t_idx),    sizeof(int)))    return false;
    if (!f.read(reinterpret_cast<char*>(&r.re),       sizeof(double))) return false;
    if (!f.read(reinterpret_cast<char*>(&r.im),       sizeof(double))) return false;
    return true;
}

static void write_record(std::ofstream& f, const Record& r) {
    f.write(reinterpret_cast<const char*>(&r.i_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.j_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.k_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.omega_idx),sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.t_idx),    sizeof(int));
    f.write(reinterpret_cast<const char*>(&r.re),       sizeof(double));
    f.write(reinterpret_cast<const char*>(&r.im),       sizeof(double));
}

// ─── Main ─────────────────────────────────────────────────────────────────────

int main(int argc, char** argv) {
    // Optional: let the user pass the data directory as a CLI argument
    std::string data_dir = "data";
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

    // ── Open E-field input files ─────────────────────────────────────────────
    const std::string ex_in_path = data_dir + "/Ex_all.bin";
    const std::string ey_in_path = data_dir + "/Ey_all.bin";
    const std::string ez_in_path = data_dir + "/Ez_all.bin";

    std::ifstream ex_in(ex_in_path, std::ios::binary);
    std::ifstream ey_in(ey_in_path, std::ios::binary);
    std::ifstream ez_in(ez_in_path, std::ios::binary);

    if (!ex_in) { std::cerr << "Error: cannot open " << ex_in_path << "\n"; return 1; }
    if (!ey_in) { std::cerr << "Error: cannot open " << ey_in_path << "\n"; return 1; }
    if (!ez_in) { std::cerr << "Error: cannot open " << ez_in_path << "\n"; return 1; }

    // ── Open E-field output files ────────────────────────────────────────────
    const std::string ex_out_path = data_dir + "/Ex_prime_all.bin";
    const std::string ey_out_path = data_dir + "/Ey_prime_all.bin";
    const std::string ez_out_path = data_dir + "/Ez_prime_all.bin";

    std::ofstream ex_out(ex_out_path, std::ios::binary);
    std::ofstream ey_out(ey_out_path, std::ios::binary);
    std::ofstream ez_out(ez_out_path, std::ios::binary);

    if (!ex_out) { std::cerr << "Error: cannot open " << ex_out_path << " for write\n"; return 1; }
    if (!ey_out) { std::cerr << "Error: cannot open " << ey_out_path << " for write\n"; return 1; }
    if (!ez_out) { std::cerr << "Error: cannot open " << ez_out_path << " for write\n"; return 1; }

    // ── Read, transform, write E-field record-by-record ─────────────────────
    std::int64_t n_records_e = 0;
    std::int64_t n_mismatch_e = 0;
    Record rx, ry, rz;

    while (read_record(ex_in, rx) && read_record(ey_in, ry) && read_record(ez_in, rz)) {

        // Sanity check: all three files should have the same index tuple
        if (rx.i_idx    != ry.i_idx    || rx.i_idx    != rz.i_idx    ||
            rx.j_idx    != ry.j_idx    || rx.j_idx    != rz.j_idx    ||
            rx.k_idx    != ry.k_idx    || rx.k_idx    != rz.k_idx    ||
            rx.omega_idx != ry.omega_idx || rx.omega_idx != rz.omega_idx ||
            rx.t_idx    != ry.t_idx    || rx.t_idx    != rz.t_idx) {
            ++n_mismatch_e;
            if (n_mismatch_e <= 10) {
                std::cerr << "Warning (E): index mismatch at record " << n_records_e
                          << "  Ex=(" << rx.i_idx << "," << rx.j_idx << "," << rx.k_idx << "," << rx.omega_idx << "," << rx.t_idx << ")"
                          << "  Ey=(" << ry.i_idx << "," << ry.j_idx << "," << ry.k_idx << "," << ry.omega_idx << "," << ry.t_idx << ")"
                          << "  Ez=(" << rz.i_idx << "," << rz.j_idx << "," << rz.k_idx << "," << rz.omega_idx << "," << rz.t_idx << ")\n";
            }
        }

        // Apply Ry(+θ) to both real and imaginary parts independently
        //   Ex' = cos θ * Ex + sin θ * Ez
        //   Ey' = Ey
        //   Ez' = -sin θ * Ex + cos θ * Ez

        Record out_x = rx;  // copy index fields from Ex record
        Record out_y = rx;
        Record out_z = rx;

        out_x.re =  c_theta * rx.re + s_theta * rz.re;
        out_x.im =  c_theta * rx.im + s_theta * rz.im;

        out_y.re =  ry.re;
        out_y.im =  ry.im;

        out_z.re = -s_theta * rx.re + c_theta * rz.re;
        out_z.im = -s_theta * rx.im + c_theta * rz.im;

        write_record(ex_out, out_x);
        write_record(ey_out, out_y);
        write_record(ez_out, out_z);

        ++n_records_e;

        if (n_records_e % 10000 == 0) {
            std::cout << "  Processed " << n_records_e << " E records...\n";
            ex_out.flush(); ey_out.flush(); ez_out.flush();
        }
    }

    // Check for unexpected EOF on only one file (length mismatch)
    bool ex_eof = ex_in.eof(), ey_eof = ey_in.eof(), ez_eof = ez_in.eof();
    if (ex_eof != ey_eof || ex_eof != ez_eof) {
        std::cerr << "Warning (E): input files have different lengths! "
                  << "(Ex_eof=" << ex_eof << " Ey_eof=" << ey_eof << " Ez_eof=" << ez_eof << ")\n";
    }

    ex_out.flush(); ey_out.flush(); ez_out.flush();
    ex_in.close();  ey_in.close();  ez_in.close();
    ex_out.close(); ey_out.close(); ez_out.close();

    // ── Open B-field input files ─────────────────────────────────────────────
    const std::string bx_in_path = data_dir + "/Bx_all.bin";
    const std::string by_in_path = data_dir + "/By_all.bin";
    const std::string bz_in_path = data_dir + "/Bz_all.bin";

    std::ifstream bx_in(bx_in_path, std::ios::binary);
    std::ifstream by_in(by_in_path, std::ios::binary);
    std::ifstream bz_in(bz_in_path, std::ios::binary);

    if (!bx_in) { std::cerr << "Error: cannot open " << bx_in_path << "\n"; return 1; }
    if (!by_in) { std::cerr << "Error: cannot open " << by_in_path << "\n"; return 1; }
    if (!bz_in) { std::cerr << "Error: cannot open " << bz_in_path << "\n"; return 1; }

    // ── Open B-field output files ────────────────────────────────────────────
    const std::string bx_out_path = data_dir + "/Bx_prime_all.bin";
    const std::string by_out_path = data_dir + "/By_prime_all.bin";
    const std::string bz_out_path = data_dir + "/Bz_prime_all.bin";

    std::ofstream bx_out(bx_out_path, std::ios::binary);
    std::ofstream by_out(by_out_path, std::ios::binary);
    std::ofstream bz_out(bz_out_path, std::ios::binary);

    if (!bx_out) { std::cerr << "Error: cannot open " << bx_out_path << " for write\n"; return 1; }
    if (!by_out) { std::cerr << "Error: cannot open " << by_out_path << " for write\n"; return 1; }
    if (!bz_out) { std::cerr << "Error: cannot open " << bz_out_path << " for write\n"; return 1; }

    // ── Read, transform, write B-field record-by-record ─────────────────────
    std::int64_t n_records_b = 0;
    std::int64_t n_mismatch_b = 0;
    Record bx, by, bz;

    while (read_record(bx_in, bx) && read_record(by_in, by) && read_record(bz_in, bz)) {

        // Sanity check: all three files should have the same index tuple
        if (bx.i_idx    != by.i_idx    || bx.i_idx    != bz.i_idx    ||
            bx.j_idx    != by.j_idx    || bx.j_idx    != bz.j_idx    ||
            bx.k_idx    != by.k_idx    || bx.k_idx    != bz.k_idx    ||
            bx.omega_idx != by.omega_idx || bx.omega_idx != bz.omega_idx ||
            bx.t_idx    != by.t_idx    || bx.t_idx    != bz.t_idx) {
            ++n_mismatch_b;
            if (n_mismatch_b <= 10) {
                std::cerr << "Warning (B): index mismatch at record " << n_records_b
                          << "  Bx=(" << bx.i_idx << "," << bx.j_idx << "," << bx.k_idx << "," << bx.omega_idx << "," << bx.t_idx << ")"
                          << "  By=(" << by.i_idx << "," << by.j_idx << "," << by.k_idx << "," << by.omega_idx << "," << by.t_idx << ")"
                          << "  Bz=(" << bz.i_idx << "," << bz.j_idx << "," << bz.k_idx << "," << bz.omega_idx << "," << bz.t_idx << ")\n";
            }
        }

        // Apply Ry(+θ) to both real and imaginary parts independently
        //   Bx' = cos θ * Bx + sin θ * Bz
        //   By' = By
        //   Bz' = -sin θ * Bx + cos θ * Bz

        Record out_bx = bx;  // copy index fields from Bx record
        Record out_by = bx;
        Record out_bz = bx;

        out_bx.re =  c_theta * bx.re + s_theta * bz.re;
        out_bx.im =  c_theta * bx.im + s_theta * bz.im;

        out_by.re =  by.re;
        out_by.im =  by.im;

        out_bz.re = -s_theta * bx.re + c_theta * bz.re;
        out_bz.im = -s_theta * bx.im + c_theta * bz.im;

        write_record(bx_out, out_bx);
        write_record(by_out, out_by);
        write_record(bz_out, out_bz);

        ++n_records_b;

        if (n_records_b % 10000 == 0) {
            std::cout << "  Processed " << n_records_b << " B records...\n";
            bx_out.flush(); by_out.flush(); bz_out.flush();
        }
    }

    // Check for unexpected EOF on only one file (length mismatch)
    bool bx_eof = bx_in.eof(), by_eof = by_in.eof(), bz_eof = bz_in.eof();
    if (bx_eof != by_eof || bx_eof != bz_eof) {
        std::cerr << "Warning (B): input files have different lengths! "
                  << "(Bx_eof=" << bx_eof << " By_eof=" << by_eof << " Bz_eof=" << bz_eof << ")\n";
    }

    bx_out.flush(); by_out.flush(); bz_out.flush();
    bx_in.close();  by_in.close();  bz_in.close();
    bx_out.close(); by_out.close(); bz_out.close();

    std::cout << "\nDone.\n"
              << "  E records processed : " << n_records_e << "\n"
              << "  E index mismatches  : " << n_mismatch_e << "\n"
              << "  E output files      : " << ex_out_path << "\n"
              << "                        " << ey_out_path << "\n"
              << "                        " << ez_out_path << "\n"
              << "  E bytes per output  : " << (n_records_e * RECORD_BYTES) << " bytes each\n"
              << "  B records processed : " << n_records_b << "\n"
              << "  B index mismatches  : " << n_mismatch_b << "\n"
              << "  B output files      : " << bx_out_path << "\n"
              << "                        " << by_out_path << "\n"
              << "                        " << bz_out_path << "\n"
              << "  B bytes per output  : " << (n_records_b * RECORD_BYTES) << " bytes each\n";

    return (n_mismatch_e > 0 || n_mismatch_b > 0) ? 2 : 0;
}
