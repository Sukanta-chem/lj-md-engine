import numpy as np

def compute_temperature(velocities):
    #Compute instantaneous temperature (reduced units).
    natom = len(velocities)
    kinetic = 0.5 * np.sum(velocities**2)
    dof = 3 * natom - 3
    T = 2.0 * kinetic / dof
    return T
