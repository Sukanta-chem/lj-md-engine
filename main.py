import numpy as np
from md.lattice import build_fcc
from md.force import compute_forces
from md.integrator import velocity_verlet
from md.thermostat import compute_temperature, berendsen_thermostat
from md.io import write_xyz
from md.io import read_input
from md.lattice import build_fcc_from_lbox
from md.units import (
    compute_time_unit,
    length_to_reduced,
    temperature_to_reduced,
    time_to_reduced,
)
from md.units import (
    length_to_real,
    temperature_to_real,
    energy_to_real,
    time_to_real,
)

params = read_input("input.in")
nstep   = int(params["nstep"])
nequil  = int(params["nequil"])
nstore  = int(params["nstore"])
nsave   = int(params["nsave"])
nprod   = nstep - nequil
natom   = int(params["natom"])
sigma   = params["sigma"]      # Å
epsilon = params["epsilon"]    # kJ/mol
mass    = params["mass"]       # amu

lbox_real = params["lbox"]     # Å
rc_real   = params["cutoff"]   # Å
dt_real   = params["dt"]       # fs

T_start_real  = params["T_start"]  # K
T_target_real = params["T_end"]    # K
tau_real      = params["tau"]      # fs
# Convert to reduced units
tau_fs = compute_time_unit(sigma, epsilon, mass)

lbox = length_to_reduced(lbox_real, sigma)
rc   = length_to_reduced(rc_real, sigma)

dt   = time_to_reduced(dt_real, tau_fs)
tau  = time_to_reduced(tau_real, tau_fs)

T_start  = temperature_to_reduced(T_start_real, epsilon)
T_target = temperature_to_reduced(T_target_real, epsilon)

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

    '''
    if step % 500 == 0:
        kinetic = 0.5 * np.sum(velocities**2)
        total = kinetic + potential
        print("Equil", step, total, T_current)
    '''

print("Switching to NVE production...")
open("traj.xyz", "w").close()

# NVE Production
energy_list = []
temp_list = []
time_list = []
ke_list = []
pe_list = []
for step in range(nprod):

    positions, velocities, forces, potential = velocity_verlet(
        positions, velocities, forces, lbox, dt, rc, compute_forces
    )

    kinetic = 0.5 * np.sum(velocities**2)
    total = kinetic + potential
    kinetic_real = energy_to_real(kinetic, epsilon)
    potential_real = energy_to_real(potential, epsilon)
    total_real = energy_to_real(total, epsilon)
    T_real = temperature_to_real(T_current, epsilon)
    energy_list.append(total_real)
    ke_list.append(kinetic_real)
    pe_list.append(potential_real)
    temp_list.append(T_real)
    T_current = compute_temperature(velocities)
    time_reduced = step * dt
    time_real = time_to_real(time_reduced, tau_fs)
    time_list.append(time_real)
    '''
    if step % 500 == 0:
        print("Prod", step, total, T_current)
    '''
    if step % 100 == 0:
        positions_real = length_to_real(positions, sigma)
        write_xyz("traj.xyz", positions_real, lbox_real, step)

np.savetxt(
    "energy.dat",
    np.column_stack((time_list, energy_list, ke_list, pe_list, temp_list)),
    header="time(fs)  total_E(kJ/mol)  kinetic_E(kJ/mol)  potential_E(kJ/mol)  temperature(K)",
    fmt="%.3f  %.5f  %.5f  %.5f  %.3f"
)
