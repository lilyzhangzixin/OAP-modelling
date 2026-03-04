# %matplotlib qt
# will replace with a lighter cpp file later, this is everything 
import numpy as np
import matplotlib.pyplot as plt
from scipy.constants import c, epsilon_0, mu_0, e, m_e, pi
from mpl_toolkits.mplot3d import Axes3D
import scipy.special as sp



def Find_Pol(waveVector):
    '''
    Finding the normalised polarisation of the wave given the wave vector and the fact that everything is polarised in the x-y plane.
    '''
    waveVector = waveVector / np.linalg.norm(waveVector)
    return np.cross(np.array([0,0,1]), waveVector)/np.linalg.norm(np.cross(waveVector, np.array([0,0,1])))

def Find_angle(vector):
    '''
    Finding the tait-bryan angles given a vector in degrees.
    Also gives the transformation matrix, assuming that the vector is propagating along x1'
    '''
    vector = vector / np.linalg.norm(vector)
    theta = np.arcsin(vector[2])
    phi = np.arctan2(vector[1], vector[0])
    alpha1 = phi
    alpha2 = theta
    transformation_matrix = np.array([[np.cos(alpha1)*np.cos(alpha2),-np.sin(alpha1),-np.cos(alpha1)*np.sin(alpha2)],
                                     [np.sin(alpha1)*np.cos(alpha2), np.cos(alpha1),-np.sin(alpha1)*np.sin(alpha2)],
                                     [np.sin(alpha2),0,np.cos(alpha2)]])
    x1 =  transformation_matrix @ np.array([1,0,0]) 
    x2 = transformation_matrix @ np.array([0,1,0])
    x3 = transformation_matrix @ np.array([0,0,1])
    return np.degrees(phi), np.degrees(theta), x1, x2, x3, transformation_matrix

def Convert_omega(omega, omega_p):
    '''
    finding the frequency in simulation units
    '''
    return omega / omega_p

def Convert_lambda(lambda_, omega_p):
    '''
    finding the wavelength in simulation units
    '''
    return lambda_ / (2 * np.pi * c / omega_p)

def Convert_Efield(Efield, omega_p):
    '''
    finding the E field in simulation units
    '''
    return Efield *((e*c)/(omega_p*m_e*c**2))

def Convert_Length(length, omega_p):
    '''
    finding the length in simulation units
    '''
    return length*(omega_p/c)

def Convert_time(time, omega_p):
    '''
    finding the time in simulation units
    '''
    return time*omega_p

def Find_Pol_Angle(waveVector, pol_vector):
    '''
    Finding the polarisation angle given the wave vector and the fact that everything is polarised in the x-y plane.
    Setting 0 degrees to be along x2 axis
    '''
    waveVector = waveVector / np.linalg.norm(waveVector)
    phi, theta, x1, x2, x3, transformation_matrix = Find_angle(waveVector)
    angle = np.arccos(np.dot(pol_vector, x2))
    return np.degrees(angle)

def boost_rank2(F, Lam):
    return Lam @ F @ Lam.T


def Find_E0(Energy, waist, FWHM):
    '''
    Finding the peak E field given the pulse energy, waist, duration and frequency from Dimu et all 2014 and derivation above
    Inputs: Energy (J), waist (m), FWHM (s), omega (rad/s)
    Outputs: E0 (V/m)
    '''
    return np.sqrt((1/epsilon_0)*(np.sqrt(8)/ (pi**(3/2))) * (4 * np.sqrt(np.log(2)) / (c*FWHM * waist**2)) * Energy)
    

class Beam:
    '''
    Initialising beam object
    Inputs: wavelendgh (m), k_vector (3d array), omega_p (rad/s), energy (J), waist (m), FWHM (s)
    '''
    def __init__(self, name, wavelength, k_vector, omega_p, energy, FWHM, f):
        self.name = name
        self.k_vector = k_vector
        self.wavelength = wavelength
        self.omega = 2 * np.pi * c / wavelength
        self.omega_sim = Convert_omega(self.omega, omega_p)
        self.waist = np.sqrt(2)*wavelength*f/ (np.pi)  # or in another way of sqrt 2
        self.waist_sim = Convert_Length(self.waist, omega_p)
        self.angle1, self.angle2, self.x1, self.x2, self.x3, self.transformation_matrix = Find_angle(k_vector)
        self.energy = energy
        self.FWHM = FWHM
        self.omega_p = omega_p
        self.E0 = Find_E0(energy, self.waist, FWHM)
        self.E0_sim = Convert_Efield(self.E0, omega_p)
        self.a0 = self.E0_sim / self.omega_sim
        self.Pol_vector = Find_Pol(k_vector)
        self.pol_angle = Find_Pol_Angle(k_vector, self.Pol_vector/np.linalg.norm(self.Pol_vector))
        self.k = 2*pi / wavelength
        self.fourWavevector = np.array([self.omega/c, self.k*self.k_vector[0], self.k*self.k_vector[1], self.k*self.k_vector[2]])
        self.field_tensor = np.zeros((4,4))
        Pol_4vector = np.array([0, self.Pol_vector[0], self.Pol_vector[1], self.Pol_vector[2]])
        for mu in range(4):
            for nu in range(4):
                self.field_tensor[mu, nu] = self.fourWavevector[mu]*Pol_4vector[nu] - self.fourWavevector[nu]*Pol_4vector[mu] 
    
        
    def print_field_tensor(self):
            print(np.array_str(self.field_tensor, precision=4, suppress_small=True))  
            
        

# Experimental parameters, omega_p is always one micron 

lambda_0 = 1e-6

# Test beam: already in the coplanar frame, so no boost needed, just rotation
Beam1 = Beam('Beam1', 0.46e-6, np.array([-1, 0.0, 0.]), 2*np.pi*c/lambda_0, 92.25, 18.789e-15, 2)
Beam2 = Beam('Beam2', 0.46e-6, np.array([0, 1, -0]), 2*np.pi*c/lambda_0, 92.25, 18.789e-15, 2)
Beam3 = Beam('Beam3', 0.92e-6, np.array([1/np.sqrt(2), -1/np.sqrt(2), 0.001]), 2*np.pi*c/lambda_0, 500, 18.789e-15, 2)

# # Realistic beam profile
# Beam1 = Beam('Beam1', 0.46e-6, np.array([-0.4976, 0.8387, -0.2215]), 2*np.pi*c/lambda_0, 92.25, 18.789e-15, 2)
# Beam2 = Beam('Beam2', 0.46e-6, np.array([-0.4975, -0.8387, -0.2215]), 2*np.pi*c/lambda_0, 92.25, 18.789e-15, 2)
# Beam3 = Beam('Beam3', 0.92e-6, np.array([0.9511, 0, -0.3090]), 2*np.pi*c/lambda_0, 500, 18.789e-15, 2)
        
def Find_Boost(Beam1, Beam2, Beam3):
    """
    Find boost parameters to a frame where the three beams are coplanar.
    Convention used here:
      k^mu = (1, -k_hat)
    Metric signature:
      (+, -, -, -)
    """
    def khat(Beam):
        v = Beam.k_vector.astype(float)
        return v / np.linalg.norm(v)

    k1 = khat(Beam1)
    k2 = khat(Beam2)
    k3 = khat(Beam3)

    # rows are (1, -k_hat)
    row1 = np.array([1.0, -k1[0], -k1[1], -k1[2]])
    row2 = np.array([1.0, -k2[0], -k2[1], -k2[2]])
    row3 = np.array([1.0, -k3[0], -k3[1], -k3[2]])
    A = np.vstack([row1, row2, row3])

    # nullspace via SVD
    U, S, Vh = np.linalg.svd(A)
    N = Vh[-1, :]              # candidate normal 4-vector (up to scale)

    N0 = N[0]
    Nv = N[1:]
    Nv2 = float(np.dot(Nv, Nv))

    # We need N spacelike: N0^2 - |Nv|^2 < 0  <=>  N0^2 < |Nv|^2
    if N0**2 >= Nv2:
        raise ValueError("No inertial frame makes the three beams coplanar (N is not spacelike).")

    # Boost that makes N0' = 0
    beta_vec = (N0 / Nv2) * Nv
    beta_mag = float(np.linalg.norm(beta_vec))
    gamma = 1.0 / np.sqrt(1.0 - beta_mag**2)

    return beta_vec, beta_mag, gamma, N, S


beta_vec, beta_mag, gamma, N, S = Find_Boost(Beam1, Beam2, Beam3)
print(f'The boost vector is {beta_vec}, with magnitude {beta_mag}, and gamma factor {gamma}.')

def Rot_Matrix(N):
    '''
    Return the lorentz rotation matrix that rotates the vector N to align with the z-axis.
    '''
    N = np.array(N, dtype=float)/np.linalg.norm(N)
    theta = np.arccos(N[2])
    phi = np.arctan2(N[1], N[0])
    Rz_phi = np.array([[np.cos(-phi), -np.sin(-phi), 0],
                       [np.sin(-phi),  np.cos(-phi), 0],
                       [0,             0,            1]])
    Ry_theta = np.array([[ np.cos(-theta), 0, np.sin(-theta)],
                         [ 0,              1, 0            ],
                         [-np.sin(-theta), 0, np.cos(-theta)]])
    R = Ry_theta @ Rz_phi
    Lam = np.eye(4)
    Lam[1:, 1:] = R
    return Lam

def Boost_Matrix(beta_vec):
    beta_vec = np.array(beta_vec, dtype=float)
    b2 = beta_vec @ beta_vec
    if b2 >= 1:
        raise ValueError("Error: |beta| must be < 1.")
    gamma = 1.0 / np.sqrt(1.0 - b2)

    Lam = np.eye(4)

    # time-time
    Lam[0,0] = gamma

    # time-space
    Lam[0, 1:] = -gamma * beta_vec

    # space-time
    Lam[1:, 0] = -gamma * beta_vec

    # spatial block
    if b2 > 0:
        Lam[1:, 1:] = (
            np.eye(3)
            + ((gamma - 1.0) / b2) * np.outer(beta_vec, beta_vec)
        )

    return Lam

def Find_Boost_Rotate(beta_vec, N):
    Boost = Boost_Matrix(beta_vec)
    Boosted_N = Boost@N
    Boost_Rotated = Rot_Matrix(Boosted_N[1:]) @ Boost
    return Boost_Rotated


print("The Lorentz boost matrix is:")
Boost_Rotated = Find_Boost_Rotate(beta_vec, N)


# try a simple rotation matrix along z

Boost_Rotated = np.array([[1, 0, 0, 0],
                         [0, np.cos(np.radians(30)), -np.sin(np.radians(30)), 0],
                         [0, np.sin(np.radians(30)),  np.cos(np.radians(30)), 0],
                         [0, 0, 0, 1]])

# try a simple rotation matrix along y
Boost_Rotated = np.array([[1, 0, 0, 0],
                          [0, np.cos(np.radians(30)), 0, np.sin(np.radians(30))],
                          [0, 0, 1, 0],
                          [0, -np.sin(np.radians(30)), 0, np.cos(np.radians(30))]])

# try a simple rotation matrix along x
Boost_Rotated = np.array([[1, 0, 0, 0],
                          [0, 1, 0, 0],
                          [0, 0, np.cos(np.radians(30)), -np.sin(np.radians(30))],
                          [0, 0, np.sin(np.radians(30)),  np.cos(np.radians(30))]])

# Try a pure boost along x-axis
beta = 0.1
Boost_Rotated = np.array([
    [1/np.sqrt(1-beta**2), -beta/np.sqrt(1-beta**2), 0, 0],
    [-beta/np.sqrt(1-beta**2), 1/np.sqrt(1-beta**2), 0, 0],
    [0, 0, 1, 0],
    [0, 0, 0, 1]
])

# Try a pure boost along y-axis
# Boost_Rotated = np.array([
#     [1/np.sqrt(1-beta**2), 0, -beta/np.sqrt(1-beta**2), 0],
#     [0, 1, 0, 0],
#     [-beta/np.sqrt(1-beta**2), 0, 1/np.sqrt(1-beta**2), 0],
#     [0, 0, 0, 1]
# ])

# # # Along z axis
# beta_z = 0.9
# Boost_Rotated = np.array([
#     [1/np.sqrt(1-beta_z**2), 0, 0, -beta_z/np.sqrt(1-beta_z**2)],
#     [0, 1, 0, 0],
#     [0, 0, 1, 0],
#     [-beta_z/np.sqrt(1-beta_z**2), 0, 0, 1/np.sqrt(1-beta_z**2)]
# ])

# Nothing
# Boost_Rotated = np.eye(4)

Boost_Rotated_Inverse = np.linalg.inv(Boost_Rotated)
print(Boost_Rotated)
with open('data/lorentz_transform_matrix.txt', 'w') as f:
    for row in Boost_Rotated:
        for val in row:
            f.write(f"{val} ")
        f.write('\n')
        
with open('data/lorentz_transform_matrix_inverse.txt', 'w') as f:
    for row in Boost_Rotated_Inverse:
        for val in row:
            f.write(f"{val} ")
        f.write('\n')