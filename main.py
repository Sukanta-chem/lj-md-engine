import numpy as np
from md.lattice import build_fcc
from md.force import compute_forces
from md.integrator import velocity_verlet
from md.thermostat import compute_temperature, berendsen_thermostat

# Simulation parameters
natom = 256
density = 0.8442
rc = 2.5
dt = 0.005

nequil = 5000       # heating steps
nprod = 5000        # NVE steps

T_start = 0.1
T_target = 1.5
tau = 1.0           # thermostat coupling

# Initialize system
positions, lbox = build_fcc(natom, density)

velocities = np.random.randn(natom, 3)
velocities -= np.mean(velocities, axis=0)

# scale velocities to T_start
T_init = compute_temperature(velocities)
velocities *= np.sqrt(T_start / T_init)

forces, potential = compute_forces(positions, lbox, rc)

print("Starting heating phase...")

# Heating phase
for step in range(nequil):

    positions, velocities, forces, potential = velocity_verlet(
        positions, velocities, forces, lbox, dt, rc, compute_forces
    )

    T_current = compute_temperature(velocities)

    velocities = berendsen_thermostat(
        velocities, T_current, T_target, dt, tau
    )

    if step % 500 == 0:
        kinetic = 0.5 * np.sum(velocities**2)
        total = kinetic + potential
        print("Equil", step, total, T_current)

print("Switching to NVE production...")

# NVE Production
for step in range(nprod):

    positions, velocities, forces, potential = velocity_verlet(
        positions, velocities, forces, lbox, dt, rc, compute_forces
    )

    kinetic = 0.5 * np.sum(velocities**2)
    total = kinetic + potential
    T_current = compute_temperature(velocities)

    if step % 500 == 0:
        print("Prod", step, total, T_current)
