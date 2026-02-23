# Lennard–Jones Molecular Dynamics Engine (Argon)

A clean, academically structured Molecular Dynamics (MD) engine written entirely from scratch in Python.

This project simulates Argon atoms interacting via the Lennard–Jones (LJ) potential using real physical units (Å, fs, kJ/mol, K), while internally operating in reduced LJ units for numerical stability and correctness.

---

## Features

- 3D FCC lattice initialization
- Periodic Boundary Conditions (PBC)
- Minimum Image Convention (MIC)
- Lennard–Jones potential with shifted cutoff
- Velocity Verlet integrator
- Berendsen thermostat for equilibration
- NVE production validation
- Real-unit input and output
- Energy conservation verification

---

## Physical Model

### Lennard–Jones Potential

U(r) = 4ε[(σ/r)^12 − (σ/r)^6]

A shifted potential is applied at the cutoff radius to ensure continuity of the potential energy.

### Integration Algorithm

Velocity Verlet scheme:

v(t + dt/2) = v(t) + (dt/2) F(t)  
r(t + dt)   = r(t) + dt v(t + dt/2)  
v(t + dt)   = v(t + dt/2) + (dt/2) F(t + dt)

---

## Units

Input units:
- Length: Å
- Energy: kJ/mol
- Mass: amu
- Time: fs
- Temperature: K

Internally converted to reduced Lennard–Jones units.

Output files:
- energy.dat → time (fs), total energy (kJ/mol), temperature (K)
- traj.xyz   → atomic coordinates in Å

---

## Validation

The implementation was validated by:

- Newton’s third law verification (ΣF ≈ 0)
- Stable NVE energy conservation
- Relative energy fluctuation ~ 10⁻⁶
- Melting of FCC Argon near 120 K

---

## How to Run

Create virtual environment:

    python3 -m venv venv
    source venv/bin/activate
    pip install numpy matplotlib

Run simulation:

    python main.py

Generate plots:

    python plot_energy.py

---

## Reproducibility

All output files (energy.dat, traj.xyz, plots) are generated at runtime and are not stored in the repository.

---

## Author

Sukanta Halder  
M.Sc. Chemistry Student,
IIT Kharagpur

