import numpy as np

def velocity_verlet(positions, velocities, forces, lbox, dt, rc, force_function):
    #Perform one Velocity Verlet step.
    
    # half-step velocity
    velocities += 0.5 * dt * forces

    # update positions
    positions += dt * velocities

    # apply periodic wrapping
    positions %= lbox

    # compute new forces
    new_forces, potential = force_function(positions, lbox, rc)

    # complete velocity step
    velocities += 0.5 * dt * new_forces

    return positions, velocities, new_forces, potential
