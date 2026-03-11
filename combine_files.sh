#!/bin/bash
# combine_spectral_files.sh
# Combines spectral decomposition output files from multiple MPI ranks

echo "=== Combining Spectral Binary Files ==="
echo ""

# Combine each field component
for comp in Ex Ey Ez Bx By Bz; do
    if ls data/${comp}.rank*.bin 1> /dev/null 2>&1; then
        echo "  Combining ${comp}.rank*.bin → ${comp}_all.bin"
        cat data/${comp}.rank*.bin > data/${comp}_all.bin
        
        # Check output size
        size=$(stat -f%z "data/${comp}_all.bin" 2>/dev/null || stat -c%s "data/${comp}_all.bin" 2>/dev/null)
        records=$((size / 36))  # 36 bytes per record
        echo "    Created ${comp}_all.bin: $size bytes = $records records"

        # Delete per-rank files now that they are combined
        rm data/${comp}.rank*.bin
        echo "    Deleted data/${comp}.rank*.bin"
    else
        echo "  Warning: No ${comp}.rank*.bin files found"
    fi
done

echo ""
echo "Done! Combined files:"
ls -lh data/*_all.bin 2>/dev/null || echo "  No combined files created"

echo ""
echo "Record format: [int i_idx][int j_idx][int k_idx][int omega_idx][int time_idx][double real][double imag] = 36 bytes"