import numpy as np

def compute_temperature(velocities):
    #Compute instantaneous temperature (reduced units).
    natom = len(velocities)
    kinetic = 0.5 * np.sum(velocities**2)
    dof = 3 * natom - 3
    T = 2.0 * kinetic / dof
    return T

def berendsen_thermostat(velocities, T_current, T_target, tau, dt):

    if T_current <= 1e-12:
        return velocities

    factor = 1.0 + (dt / tau) * (T_target / T_current - 1.0)

    if factor < 0.0:
        factor = 0.0

    lambda_factor = np.sqrt(factor)

    return velocities * lambda_factor
