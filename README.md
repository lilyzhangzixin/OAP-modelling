# MPI-Parallelized Time-Domain E/B Field Computation

Computes complex electromagnetic (E/B) field components for multiple spatial points, time values, and monochromatic frequency components using MPI parallelization and numerical integration (Cuba library).

---

## Files

### `calculate_fields_3D.cpp`
Main program that orchestrates the parallel computation:
- Reads spatial grid points from CSV file
- Distributes work across MPI ranks
- Iterates over time and frequency grids
- Calls Cuba integration for each (x,y,z,t,ω) combination
- Writes binary output files with 4D indexing

### `cuba_OAP_EBcomponents.cpp`
Numerical integration implementation:
- Defines the integrand for E and B field components
- Uses Cuba's Cuhre algorithm for 2D adaptive integration
- Computes complex fields with OMEGA-dependent wavenumber
- Returns 6 complex values (Ex, Ey, Ez, Bx, By, Bz)

### `produce_points_for_scan_3D.cpp`
3D point generator for `points.csv`:
- Builds a 3D grid in the O' frame
- Converts coordinates into the O frame using OAP geometry
- Writes `i,j,k,x,y,z` rows to CSV

### `Params.h`
Parameter structure with default values:
- Physical parameters (focal length, wavelength, aperture size, etc.)
- Beam envelope parameters (sigma_x, sigma_y, amplitude)
- Computational parameters (MPI rank, verbose control)
- All parameters have defaults and can be overridden in code

---

## Input Requirements

### Input File: `points.csv`
CSV format with header line:
```
i,j,k,x,y,z
0,0,0,0.000,0.000,1.500
0,1,0,0.000,0.001,1.500
...
```
- `i,j,k`: Grid indices for output organization
- `x,y,z`: Spatial coordinates (meters)

### Configurable Parameters (namespace in `calculate_fields_3D.cpp`)
- **`c`**: Speed of light (m/s)
- **`wavelength`**: Central wavelength (m)
- **`N_omega`**: Number of omega points
- **`delta_omega`**: Angular frequency spacing (rad/s)
- **`omega_center`**: $2\pi c/\lambda$ (derived)
- **`omega_min`, `omega_max`**: Frequency bounds (derived)
- **`t_min`, `t_max`**: Time range (s)
- **`N_time`**: Number of time points
- **`d_time`**: Time spacing (derived)

### Configurable Parameters (namespace in `produce_points_for_scan_3D.cpp`)
- **`x_min`, `x_max`, `Nx`**: X range and number of points
- **`y_min`, `y_max`, `Ny`**: Y range and number of points
- **`z_min`, `z_max`, `Nz`**: Z range and number of points

### Default Parameters (`Params.h`)
- **`d`**: OAP radius 
- **`d_OAD`**: distance of OAP centre from origin in lab frame (See Labate's paper)
- **`xP`, `yP`, `zP`**: Observation points in lab frame
- **`f_f`**: OAP focal length
- **`wavelength`**: Central wavelength of the incoming beam
- **`delta`**: Polarisation angle
- **`z0_prime`**: Initial reference point where phase is 0
- **`A0`**: Electric field amplitude
- **`n`**: Super-Gaussian order
- **`sigma_x`, `sigma_y`**: 1.0
- **`t`**: Time
- **`OMEGA`**: Frequency components
- **`mpi_rank`**: 0
- **`first_call`**: true, used for analysis purposes

---

## Parallelization

**MPI-based spatial parallelization:**
1. Rank 0 reads all spatial points from `points.csv`
2. Points are distributed across ranks using block distribution (MPI_Scatterv)
3. Each rank independently computes E/B fields for its assigned points
4. Each rank writes its own output files (no inter-rank communication during computation)

**Computation structure per rank:**
```
for each spatial point:
    for each time value:
        for each omega frequency:
            compute E/B fields via Cuba integration
            write to binary output files
```

**Total computations:** `N_spatial × N_time × N_omega`

---

## Output Files

### Binary Files (6 per rank)
- **Naming:** `Ex_omega.rankNN.bin`, `Ey_omega.rankNN.bin`, `Ez_omega.rankNN.bin`, `Bx_omega.rankNN.bin`, `By_omega.rankNN.bin`, `Bz_omega.rankNN.bin`
- **Format:** Binary records, 32 bytes each
  ```
  [int32 i_idx][int32 j_idx][int32 omega_idx][int32 time_idx][double real][double imag]
  ```
- **Indexing:** 4D indexing allows reconstruction of full E/B(x,y,z,t,ω) arrays

---

## Compilation

Requires MPI compiler and Cuba library.

**Basic compilation:**
```bash
mpic++ -o calculate_fields_3D calculate_fields_3D.cpp cuba_OAP_EBcomponents.cpp \
       -I/path/to/cuba/include -L/path/to/cuba/lib -lcuba -lm
```

**With optimization:**
```bash
mpic++ -O3 -march=native -o calculate_fields_3D \
       calculate_fields_3D.cpp cuba_OAP_EBcomponents.cpp \
       -I/path/to/cuba/include -L/path/to/cuba/lib -lcuba -lm
```

**Example (if Cuba is in `../Cuba-4.2.2`):**
```bash
mpic++ -O3 -o calculate_fields_3D calculate_fields_3D.cpp cuba_OAP_EBcomponents.cpp \
       -I../Cuba-4.2.2 -L../Cuba-4.2.2 -lcuba -lm
```

---

## Running

### Serial execution:
```bash
./calculate_fields_3D
```

### MPI parallel execution:
```bash
mpirun -np 4 ./calculate_fields_3D
```

### With SLURM:
```bash
srun -n 16 ./calculate_fields_3D
```

---

## Output

**Console output (rank 0):**
- Grid configuration (omega and time ranges)
- Progress updates every 10 spatial points
- Computation rate (computations/second)
- Summary statistics (total time, average time per computation)
- Estimated output file sizes

**Binary output files:**
- 6 files per rank containing complex field components
- Files can be post-processed to reconstruct full field distributions
- Use Python/NumPy or similar tools to read binary records

---

## Performance Notes

- **Memory usage:** Scales with number of spatial points per rank
- **Computation time:** Each (x,y,z,t,ω) evaluation requires adaptive 2D integration
- **I/O:** Periodic flushing every 100 computations prevents data loss
- **Scaling:** Near-linear scaling with number of MPI ranks (spatial parallelization only)

---

## Dependencies

- **MPI:** OpenMPI, MPICH, or compatible implementation
- **Cuba library:** Version 4.2+ for adaptive multidimensional integration
- **C++ compiler:** C++11 or later with `<complex>`, `<array>`, `<chrono>` support
