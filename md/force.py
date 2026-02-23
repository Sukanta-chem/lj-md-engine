import numpy as np

def minimum_image(rij, lbox):
    return rij - lbox * np.round(rij / lbox)


def compute_forces(positions, lbox, rc):
    
    #Compute LJ forces and potential energy in Reduced units.
    natom = len(positions)
    forces = np.zeros_like(positions)
    potential = 0.0

    rc2 = rc * rc

    # shifted potential at cutoff
    inv_rc2 = 1.0 / rc2
    inv_rc6 = inv_rc2 ** 3
    inv_rc12 = inv_rc6 ** 2
    U_shift = 4.0 * (inv_rc12 - inv_rc6)

    for i in range(natom - 1):
        for j in range(i + 1, natom):

            rij = positions[i] - positions[j]
            rij = minimum_image(rij, lbox)

            r2 = np.dot(rij, rij)

            if r2 < rc2:

                inv_r2 = 1.0 / r2
                inv_r6 = inv_r2 ** 3
                inv_r12 = inv_r6 ** 2

                # LJ potential
                U = 4.0 * (inv_r12 - inv_r6)
                potential += U - U_shift

                # LJ force magnitude factor
                force_scalar = 24.0 * inv_r2 * (2.0 * inv_r12 - inv_r6)

                fij = force_scalar * rij

                forces[i] += fij
                forces[j] -= fij

    return forces, potential
