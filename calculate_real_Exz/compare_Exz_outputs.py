#!/usr/bin/env python3
import os
import struct
import sys
import math
from typing import Tuple, Optional

# Record layouts (little-endian, consistent with C++ defaults on x86/macOS):
# Complex components (Ex_all.bin, Ez_all.bin):
#   [int i][int j][int k][int omega][int time][double real][double imag]  = 36 bytes
# Real components (Ex_real_all.bin, Ez_real_all.bin):
#   [int i][int j][int k][int omega][int time][double value]              = 28 bytes

REC_FMT_COMPLEX = "<iiiii dd"   # 5 ints, 2 doubles
REC_FMT_REAL    = "<iiiii d"    # 5 ints, 1 double
REC_SIZE_COMPLEX = struct.calcsize(REC_FMT_COMPLEX)
REC_SIZE_REAL    = struct.calcsize(REC_FMT_REAL)


def read_record_complex(f, label: str) -> Optional[Tuple[Tuple[int, int, int, int, int], float]]:
    data = f.read(REC_SIZE_COMPLEX)
    if not data:
        return None
    if len(data) != REC_SIZE_COMPLEX:
        raise ValueError(f"Truncated record in {label}")
    i, j, k, w, t, real_part, imag_part = struct.unpack(REC_FMT_COMPLEX, data)
    return (i, j, k, w, t), real_part


def read_record_real(f, label: str) -> Optional[Tuple[Tuple[int, int, int, int, int], float]]:
    data = f.read(REC_SIZE_REAL)
    if not data:
        return None
    if len(data) != REC_SIZE_REAL:
        raise ValueError(f"Truncated record in {label}")
    i, j, k, w, t, val = struct.unpack(REC_FMT_REAL, data)
    return (i, j, k, w, t), val


def compare_component(name: str, complex_path: str, real_path: str,
                      rel_tol: float, max_report: int) -> int:
    if not os.path.isfile(complex_path):
        print(f"ERROR: {name}: complex file not found: {complex_path}")
        return -1
    if not os.path.isfile(real_path):
        print(f"ERROR: {name}: real file not found: {real_path}")
        return -1

    size_c = os.path.getsize(complex_path)
    size_r = os.path.getsize(real_path)

    if size_c % REC_SIZE_COMPLEX != 0:
        print(f"WARNING: {name}: complex file size {size_c} is not a multiple of record size {REC_SIZE_COMPLEX}")
    if size_r % REC_SIZE_REAL != 0:
        print(f"WARNING: {name}: real file size {size_r} is not a multiple of record size {REC_SIZE_REAL}")

    nrec_c = size_c // REC_SIZE_COMPLEX
    nrec_r = size_r // REC_SIZE_REAL

    if nrec_c != nrec_r:
        print(f"WARNING: {name}: different record counts: complex={nrec_c}, real={nrec_r}")

    nrec = min(nrec_c, nrec_r)

    mismatches = 0

    print(f"\n[{name}] Comparing {nrec} records with relative tolerance={rel_tol} (fractional)...")

    with open(complex_path, "rb") as f_c, open(real_path, "rb") as f_r:
        for idx in range(nrec):
            rec_c = read_record_complex(f_c, complex_path)
            rec_r = read_record_real(f_r, real_path)

            if rec_c is None or rec_r is None:
                break

            key_c, val_c = rec_c
            key_r, val_r = rec_r

            if key_c != key_r:
                print(f"[{name}] KEY MISMATCH at record {idx}: complex key={key_c}, real key={key_r}")
                mismatches += 1
                if mismatches >= max_report:
                    print(f"[{name}] Reached max_report mismatches; stopping early.")
                    break
                continue

            # Compare values using percentage (relative) difference only
            denom = max(abs(val_r), 1e-15)
            rel_diff = abs(val_c - val_r) / denom
            if rel_diff > rel_tol:
                if mismatches < max_report:
                    i, j, k, w, t = key_c
                    print(
                        f"[{name}] VALUE MISMATCH at record {idx}, key=(i={i}, j={j}, k={k}, omega={w}, time={t}):"
                        f" complex.real={val_c:.16e}, real={val_r:.16e}, rel_diff={rel_diff:.3e}, rel_tol={rel_tol:.3e}"
                    )
                mismatches += 1
                if mismatches >= max_report:
                    print(f"[{name}] Reached max_report mismatches; stopping early.")
                    break

    if mismatches == 0:
        print(f"[{name}] All compared records match within tolerance.")
    else:
        print(f"[{name}] Total mismatches found: {mismatches} (reported up to {max_report})")

    return mismatches


def main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Compare Ex/Ez real outputs vs real parts of complex Ex/Ez using relative (percentage) difference only"
    )
    parser.add_argument("--ex_all", default="../data/Ex_all.bin", help="Path to Ex_all.bin (default: ../data/Ex_all.bin)")
    parser.add_argument("--ex_real_all", default="../data/Ex_real_all.bin", help="Path to Ex_real_all.bin (default: ../data/Ex_real_all.bin)")
    parser.add_argument("--ez_all", default="../data/Ez_all.bin", help="Path to Ez_all.bin (default: ../data/Ez_all.bin)")
    parser.add_argument("--ez_real_all", default="../data/Ez_real_all.bin", help="Path to Ez_real_all.bin (default: ../data/Ez_real_all.bin)")
    parser.add_argument("--rel_tol", type=float, default=1e-5, help="Relative tolerance (fractional, e.g. 1e-4 = 0.01%)")
    parser.add_argument("--max_report", type=int, default=10, help="Maximum number of mismatches to print (default: 10)")

    args = parser.parse_args()

    # Compare Ex
    mismatches_ex = compare_component(
        "Ex",
        args.ex_all,
        args.ex_real_all,
        args.rel_tol,
        args.max_report,
    )

    # Compare Ez
    mismatches_ez = compare_component(
        "Ez",
        args.ez_all,
        args.ez_real_all,
        args.rel_tol,
        args.max_report,
    )

    if mismatches_ex == 0 and mismatches_ez == 0:
        print("\nBoth Ex and Ez match within tolerance.")
    else:
        print("\nSummary:")
        print(f"  Ex mismatches: {mismatches_ex if mismatches_ex >= 0 else 'N/A (file error)'}")
        print(f"  Ez mismatches: {mismatches_ez if mismatches_ez >= 0 else 'N/A (file error)'}")


if __name__ == "__main__":
    main()
