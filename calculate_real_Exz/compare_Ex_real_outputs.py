#!/usr/bin/env python3
import os
import struct
import sys
import math
from typing import Tuple

# Record layout (little-endian, consistent with C++ defaults on x86/macOS):
# Ex_real-style files: [int i][int j][int k][int omega][int time][double Ex_real] = 28 bytes

REC_FMT_EX_REAL = "<iiiii d"  # 5 ints, 1 double
REC_SIZE_EX_REAL = struct.calcsize(REC_FMT_EX_REAL)


def read_record_ex_real(f) -> Tuple[Tuple[int, int, int, int, int], float]:
    """Read one Ex_real-style record: returns (indices_tuple, value) or None at EOF."""
    data = f.read(REC_SIZE_EX_REAL)
    if not data:
        return None
    if len(data) != REC_SIZE_EX_REAL:
        raise ValueError("Truncated record in Ex_real_all.bin")
    i, j, k, w, t, ex_real = struct.unpack(REC_FMT_EX_REAL, data)
    return (i, j, k, w, t), ex_real


def main():
    import argparse

    parser = argparse.ArgumentParser(description="Compare two Ex_real binary files using relative (percentage) difference only")
    parser.add_argument("--file1", default="data/Ex_real_all.bin", help="Path to first Ex_real file (default: data/Ex_real_all.bin)")
    parser.add_argument("--file2", default="data/Ex_real_all_1.bin", help="Path to second Ex_real file (default: data/Ex_real_all_ref.bin)")
    parser.add_argument("--rel_tol", type=float, default=1e-10, help="Relative tolerance (fractional, e.g. 1e-4 = 0.01%)")
    parser.add_argument("--max_report", type=int, default=10, help="Maximum number of mismatches to print (default: 10)")

    args = parser.parse_args()

    if not os.path.isfile(args.file1):
        print(f"ERROR: file1 not found: {args.file1}")
        sys.exit(1)
    if not os.path.isfile(args.file2):
        print(f"ERROR: file2 not found: {args.file2}")
        sys.exit(1)

    size1 = os.path.getsize(args.file1)
    size2 = os.path.getsize(args.file2)

    if size1 % REC_SIZE_EX_REAL != 0:
        print(f"WARNING: file1 size {size1} is not a multiple of record size {REC_SIZE_EX_REAL}")
    if size2 % REC_SIZE_EX_REAL != 0:
        print(f"WARNING: file2 size {size2} is not a multiple of record size {REC_SIZE_EX_REAL}")

    nrec1 = size1 // REC_SIZE_EX_REAL
    nrec2 = size2 // REC_SIZE_EX_REAL

    if nrec1 != nrec2:
        print(f"WARNING: Different record counts: file1={nrec1}, file2={nrec2}")

    nrec = min(nrec1, nrec2)

    mismatches = 0
    max_report = args.max_report

    print(f"Comparing {nrec} records with relative tolerance={args.rel_tol} (fractional)...")

    with open(args.file1, "rb") as f1, open(args.file2, "rb") as f2:
        for idx in range(nrec):
            rec1 = read_record_ex_real(f1)
            rec2 = read_record_ex_real(f2)

            if rec1 is None or rec2 is None:
                break

            key1, val1 = rec1
            key2, val2 = rec2

            if key1 != key2:
                print(f"KEY MISMATCH at record {idx}: file1 key={key1}, file2 key={key2}")
                mismatches += 1
                if mismatches >= max_report:
                    print("Reached max_report mismatches; stopping early.")
                    break
                continue

            # Compare values using percentage (relative) difference only
            denom = max(abs(val1), abs(val2), 1e-15)
            rel_diff = abs(val1 - val2) / denom
            if rel_diff > args.rel_tol:
                if mismatches < max_report:
                    i, j, k, w, t = key1
                    print(f"VALUE MISMATCH at record {idx}, key=(i={i}, j={j}, k={k}, omega={w}, time={t}):"
                          f" file1={val1:.16e}, file2={val2:.16e}, rel_diff={rel_diff:.3e}, rel_tol={args.rel_tol:.3e}")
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
