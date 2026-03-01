# Real-Unit Lennard–Jones Molecular Dynamics Engine

A molecular dynamics (MD) engine implemented from first principles in Python for Lennard–Jones systems using real Argon parameters.  
The project emphasizes numerical stability, physical correctness, and clean modular architecture.

---

## Overview

This engine implements classical molecular dynamics for particles interacting via the Lennard–Jones potential with:

- Explicit real-unit handling (Argon: σ = 3.4 Å, ε ≈ 1 kJ/mol, m = 39.95 amu)
- Internal reduced-unit formulation for numerical robustness
- Periodic boundary conditions with minimum image convention
- Shifted potential cutoff
- Symplectic Velocity Verlet integrator
- Berendsen thermostat (equilibration only)
- Restart capability with phase inference
- Continuous energy and trajectory output

The implementation prioritizes transparency and correctness over performance optimization.

---

## Physical Model

The pair interaction is defined by the Lennard–Jones potential:

U(r) = 4ε [ (σ/r)^12 − (σ/r)^6 ]

Time evolution is performed using the Velocity Verlet scheme, ensuring time reversibility and bounded energy fluctuations in the NVE ensemble.

Temperature equilibration is achieved using a Berendsen thermostat during equilibration only.  
Production simulations are performed in the microcanonical (NVE) ensemble.

---

## Validation

The implementation has been validated through:

- Explicit enforcement of Newton’s third law (force symmetry)
- Stable NVE total energy conservation
- Relative total energy fluctuations of order 10⁻⁶ over long NVE trajectories
- Controlled heating from 5 K to 150 K
- Observation of structural melting during temperature ramp

Energy conservation confirms integrator correctness, while melting behavior demonstrates physically meaningful dynamics.

---

## Example Results

### NVE Energy Conservation

![Energy Conservation](docs/energy_components.png)

### Temperature Evolution During Heating

![Temperature Evolution](docs/temperature.png)

### Structural Melting Dynamics

![Melting Animation](docs/melting.gif)

---
## Repository Structure

```
md-lj-engine/
├── docs/
│   ├── energy_components.png
│   ├── temperature.png
│   ├── melting.gif
│   └── lj_md_report.pdf
├── energy.dat
├── input.in
├── main.py
├── md/
│   ├── force.py
│   ├── integrator.py
│   ├── io.py
│   ├── lattice.py
│   ├── restart.py
│   ├── thermostat.py
│   └── units.py
├── plot_energy.py
├── restart.dat
└── traj.xyz
```

---
## Technical Documentation

A detailed technical report describing the theoretical formulation, numerical methods, and validation procedures is available here:

📄 **[Download Technical Report (PDF)](docs/lj_md_report.pdf)**

---
## Running the Simulation

### Requirements

- Python 3.9 or higher
- NumPy
- Matplotlib (for plotting utilities)

Install dependencies:

```bash
pip install numpy matplotlib
```

---

### Running a Simulation

Execute the main driver script with an input file:

```bash
python main.py 
```

This will generate:

- `energy.dat` — kinetic, potential, and total energy output  
- `traj.xyz` — trajectory file (XYZ format)  
- `restart.dat` — restart file for continuing simulations  

---

### Restarting a Simulation

If a `restart.dat` file is present, the simulation can continue from the saved state:

```bash
python main.py 
```

The engine automatically detects the restart file and resumes without loss of continuity.

---

### Plotting Energy

To visualize energy conservation:

```bash
python plot_energy.py
```

This generates energy plots from `energy.dat`, allowing verification of NVE stability and thermostat behavior.
---

## Design Philosophy

This project was developed to ensure:

- Full algorithmic transparency  
- Explicit unit consistency  
- Reproducibility of results  
- Clean modular software design  

The codebase is intended as a reliable foundation for further extensions such as:

- Radial distribution functions (RDF)
- Virial pressure calculation
- Neighbor-list acceleration
- Alternative thermostats (e.g., Nosé–Hoover)

---

## Author

Sukanta Halder  
Indian Institute of Technology Kharagpur
