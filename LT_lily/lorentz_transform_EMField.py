import numpy as np
from pathlib import Path
import sys
import time as systm
from scipy.constants import c, epsilon_0, mu_0, e, m_e, pi


start_time = systm.time()
# read Lorentz transformation matrix
if sys.argv[1] == "Inverse":
    matrix = np.loadtxt('../data/lorentz_transform_matrix_inverse.txt')
elif sys.argv[1] == "Forward":
    matrix = np.loadtxt('../data/lorentz_transform_matrix.txt')
else:
    print("Invalid argument. Use 'Inverse' or 'Forward'.")
    sys.exit(1)
    
print("Lorentz transformation matrix:")
print(matrix)

# Read binary data
# Define record structure
record_dtype = np.dtype([
    ('i_idx', np.int32),
    ('j_idx', np.int32),
    ('k_idx', np.int32),
    ('omega_idx', np.int32),
    ('time_idx', np.int32),
    ('real', np.float64),
    ('imag', np.float64)
])

# Read binary files
dataEx = np.fromfile('../data/Ex_prime_all.bin', dtype=record_dtype)
dataEy = np.fromfile('../data/Ey_prime_all.bin', dtype=record_dtype)
dataEz = np.fromfile('../data/Ez_prime_all.bin', dtype=record_dtype)
dataBx = np.fromfile('../data/Bx_prime_all.bin', dtype=record_dtype)
dataBy = np.fromfile('../data/By_prime_all.bin', dtype=record_dtype)
dataBz = np.fromfile('../data/Bz_prime_all.bin', dtype=record_dtype)

# extract index
i_idx = np.unique(np.concatenate([dataEx['i_idx'], dataEy['i_idx'], dataEz['i_idx'], dataBx['i_idx'], dataBy['i_idx'], dataBz['i_idx']]))
j_idx = np.unique(np.concatenate([dataEx['j_idx'], dataEy['j_idx'], dataEz['j_idx'], dataBx['j_idx'], dataBy['j_idx'], dataBz['j_idx']]))
k_idx = np.unique(np.concatenate([dataEx['k_idx'], dataEy['k_idx'], dataEz['k_idx'], dataBx['k_idx'], dataBy['k_idx'], dataBz['k_idx']]))
omega_idx = np.unique(np.concatenate([dataEx['omega_idx'], dataEy['omega_idx'], dataEz['omega_idx'], dataBx['omega_idx'], dataBy['omega_idx'], dataBz['omega_idx']]))
time_idx = np.unique(np.concatenate([dataEx['time_idx'], dataEy['time_idx'], dataEz['time_idx'], dataBx['time_idx'], dataBy['time_idx'], dataBz['time_idx']]))

# lorentz transformation of fields

new_dataEx = dataEx.copy()
new_dataEy = dataEy.copy()
new_dataEz = dataEz.copy()
new_dataBx = dataBx.copy()
new_dataBy = dataBy.copy()
new_dataBz = dataBz.copy()

def Lorentz_Transform_Field(Ex, Ey, Ez, Bx, By, Bz, matrix):
    F = np.array([[0, -Ex, -Ey, -Ez],
                  [Ex, 0, -c*Bz, c*By],
                  [Ey, c*Bz, 0, -c*Bx],
                  [Ez, -c*By, c*Bx, 0]], dtype=complex)
    F_prime = matrix @ F @ matrix.T
    Ex_prime = -F_prime[0, 1]
    Ey_prime = -F_prime[0, 2]
    Ez_prime = -F_prime[0, 3]
    Bx_prime = -F_prime[2, 3]/c
    By_prime =  F_prime[1, 3]/c
    Bz_prime = -F_prime[1, 2]/c
    return Ex_prime, Ey_prime, Ez_prime, Bx_prime, By_prime, Bz_prime



# go through all the data points

N = len(dataEx)
print(N, 'points to transform, starting now...')
for idx in range(N):
    i = dataEx['i_idx'][idx]
    j = dataEx['j_idx'][idx]
    k = dataEx['k_idx'][idx]
    omega = dataEx['omega_idx'][idx]
    time = dataEx['time_idx'][idx]
    Ex = dataEx[idx]['real'] + 1j * dataEx[idx]['imag']
    Ey = dataEy[idx]['real'] + 1j * dataEy[idx]['imag']
    Ez = dataEz[idx]['real'] + 1j * dataEz[idx]['imag']
    Bx = dataBx[idx]['real'] + 1j * dataBx[idx]['imag']
    By = dataBy[idx]['real'] + 1j * dataBy[idx]['imag']
    Bz = dataBz[idx]['real'] + 1j * dataBz[idx]['imag']
                    
    # perform Lorentz transformation
    Ex_prime, Ey_prime, Ez_prime, Bx_prime, By_prime, Bz_prime = Lorentz_Transform_Field(Ex, Ey, Ez, Bx, By, Bz, matrix)
    
    # update the new data arrays
    new_dataEx['real'][idx] = Ex_prime.real
    new_dataEx['imag'][idx] = Ex_prime.imag
    new_dataEy['real'][idx] = Ey_prime.real
    new_dataEy['imag'][idx] = Ey_prime.imag
    new_dataEz['real'][idx] = Ez_prime.real
    new_dataEz['imag'][idx] = Ez_prime.imag
    new_dataBx['real'][idx] = Bx_prime.real
    new_dataBx['imag'][idx] = Bx_prime.imag
    new_dataBy['real'][idx] = By_prime.real
    new_dataBy['imag'][idx] = By_prime.imag
    new_dataBz['real'][idx] = Bz_prime.real
    new_dataBz['imag'][idx] = Bz_prime.imag
                    
# save the new data to binary files
new_dataEx.tofile('../data/Ex_all_transformed.bin')
new_dataEy.tofile('../data/Ey_all_transformed.bin')
new_dataEz.tofile('../data/Ez_all_transformed.bin')
new_dataBx.tofile('../data/Bx_all_transformed.bin')
new_dataBy.tofile('../data/By_all_transformed.bin')
new_dataBz.tofile('../data/Bz_all_transformed.bin')

end_time = systm.time()
print(f"Time taken for Lorentz transformation: {end_time - start_time:.3f} seconds, on average {(end_time - start_time)*1000 / (len(i_idx) * len(j_idx) * len(k_idx) * len(omega_idx) * len(time_idx)):.3f} ms per data point.")
print("Lorentz transformation completed and saved to new binary files, please use the *_all_transformed.bin files instead of *_transformed files.")