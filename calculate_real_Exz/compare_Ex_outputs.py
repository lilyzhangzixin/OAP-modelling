#!/usr/bin/env python3
import os
import struct
import sys
import math
from typing import Tuple

# Record layouts (little-endian, consistent with C++ defaults on x86/macOS):
# Ex_all.bin:    [int i][int j][int k][int omega][int time][double real][double imag]  = 36 bytes
# Ex_real_all.bin: [int i][int j][int k][int omega][int time][double Ex_real]          = 28 bytes

REC_FMT_EX = "<iiiii dd"   # 5 ints, 2 doubles
REC_FMT_EX_REAL = "<iiiii d"  # 5 ints, 1 double
REC_SIZE_EX = struct.calcsize(REC_FMT_EX)
REC_SIZE_EX_REAL = struct.calcsize(REC_FMT_EX_REAL)


def read_record_ex(f) -> Tuple[Tuple[int, int, int, int, int], float]:
    data = f.read(REC_SIZE_EX)
    if not data:
        return None
    if len(data) != REC_SIZE_EX:
        raise ValueError("Truncated record in Ex_all.bin")
    i, j, k, w, t, real_part, imag_part = struct.unpack(REC_FMT_EX, data)
    return (i, j, k, w, t), real_part


def read_record_ex_real(f) -> Tuple[Tuple[int, int, int, int, int], float]:
    data = f.read(REC_SIZE_EX_REAL)
    if not data:
        return None
    if len(data) != REC_SIZE_EX_REAL:
        raise ValueError("Truncated record in Ex_real_all.bin")
    i, j, k, w, t, ex_real = struct.unpack(REC_FMT_EX_REAL, data)
    return (i, j, k, w, t), ex_real


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Compare Ex_real_all vs real(Ex_all) using relative (percentage) difference only")
    parser.add_argument("--ex_all", default="data/Ex_all.bin", help="Path to Ex_all.bin (default: data/Ex_all.bin)")
    parser.add_argument("--ex_real_all", default="data/Ex_real_all.bin", help="Path to Ex_real_all.bin (default: data/Ex_real_all.bin)")
    parser.add_argument("--rel_tol", type=float, default=1e-8, help="Relative tolerance (fractional, e.g. 1e-4 = 0.01%)")
    parser.add_argument("--max_report", type=int, default=10, help="Maximum number of mismatches to print (default: 10)")

    args = parser.parse_args()

    if not os.path.isfile(args.ex_all):
        print(f"ERROR: Ex_all file not found: {args.ex_all}")
        sys.exit(1)
    if not os.path.isfile(args.ex_real_all):
        print(f"ERROR: Ex_real_all file not found: {args.ex_real_all}")
        sys.exit(1)

    size_ex = os.path.getsize(args.ex_all)
    size_ex_real = os.path.getsize(args.ex_real_all)

    if size_ex % REC_SIZE_EX != 0:
        print(f"WARNING: Ex_all size {size_ex} is not a multiple of record size {REC_SIZE_EX}")
    if size_ex_real % REC_SIZE_EX_REAL != 0:
        print(f"WARNING: Ex_real_all size {size_ex_real} is not a multiple of record size {REC_SIZE_EX_REAL}")

    nrec_ex = size_ex // REC_SIZE_EX
    nrec_ex_real = size_ex_real // REC_SIZE_EX_REAL

    if nrec_ex != nrec_ex_real:
        print(f"WARNING: Different record counts: Ex_all={nrec_ex}, Ex_real_all={nrec_ex_real}")

    nrec = min(nrec_ex, nrec_ex_real)

    mismatches = 0
    max_report = args.max_report

    print(f"Comparing {nrec} records with relative tolerance={args.rel_tol} (fractional)...")

    with open(args.ex_all, "rb") as f_ex, open(args.ex_real_all, "rb") as f_exr:
        for idx in range(nrec):
            rec_ex = read_record_ex(f_ex)
            rec_exr = read_record_ex_real(f_exr)

            if rec_ex is None or rec_exr is None:
                break

            key_ex, val_ex = rec_ex
            key_exr, val_exr = rec_exr

            if key_ex != key_exr:
                print(f"KEY MISMATCH at record {idx}: Ex_all key={key_ex}, Ex_real_all key={key_exr}")
                mismatches += 1
                if mismatches >= max_report:
                    print("Reached max_report mismatches; stopping early.")
                    break
                continue

            # Compare values using percentage (relative) difference only
            denom = max(abs(val_exr), 1e-15)
            rel_diff = abs(val_ex - val_exr) / denom
            if rel_diff > args.rel_tol:
                if mismatches < max_report:
                    i, j, k, w, t = key_ex
                    print(f"VALUE MISMATCH at record {idx}, key=(i={i}, j={j}, k={k}, omega={w}, time={t}):"
                          f" Ex_all.real={val_ex:.16e}, Ex_real={val_exr:.16e}, rel_diff={rel_diff:.3e}, rel_tol={args.rel_tol:.3e}")
                mismatches += 1
                if mismatches >= max_report:
                    print("Reached max_report mismatches; stopping early.")
                    break

    if mismatches == 0:
        print("All compared records match within tolerance.")
    else:
        print(f"Total mismatches found: {mismatches} (see above for up to {max_report} examples)")


if __name__ == "__main__":
    main()
