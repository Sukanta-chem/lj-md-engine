import numpy as np
from md.lattice import build_fcc
from md.force import compute_forces
from md.integrator import velocity_verlet
from md.thermostat import compute_temperature, berendsen_thermostat
from md.io import write_xyz
from md.io import read_input
from md.lattice import build_fcc_from_lbox

params = read_input("input.in")

nstep   = int(params["nstep"])
nequil  = int(params["nequil"])
dt      = params["dt"]
nstore  = int(params["nstore"])
nsave   = int(params["nsave"])

natom   = int(params["natom"])
lbox    = params["lbox"]
rc      = params["cutoff"]

T_start = params["T_start"]
T_target= params["T_end"]
tau     = params["tau"]

nprod = nstep - nequil

# Initialize system
positions = build_fcc_from_lbox(natom, lbox)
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
open("traj.xyz", "w").close()

# NVE Production
energy_list = []
temp_list = []
for step in range(nprod):

    positions, velocities, forces, potential = velocity_verlet(
        positions, velocities, forces, lbox, dt, rc, compute_forces
    )

    kinetic = 0.5 * np.sum(velocities**2)
    total = kinetic + potential
    energy_list.append(total)
    temp_list.append(T_current)
    T_current = compute_temperature(velocities)

    if step % 500 == 0:
        print("Prod", step, total, T_current)

    if step % 100 == 0:
        write_xyz("traj.xyz", positions, lbox, step)
np.savetxt("energy.dat", np.column_stack((energy_list, temp_list)))
