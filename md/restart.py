import numpy as np

def write_restart(filename, step, time_current, positions, velocities):

    with open(filename, "w") as f:
        f.write(f"step {step}\n")
        f.write(f"time {time_current}\n")

        f.write("positions\n")
        for p in positions:
            f.write(f"{p[0]} {p[1]} {p[2]}\n")

        f.write("velocities\n")
        for v in velocities:
            f.write(f"{v[0]} {v[1]} {v[2]}\n")


def read_restart(filename):

    with open(filename, "r") as f:
        lines = f.readlines()

    step = int(lines[0].split()[1])
    time_current = float(lines[1].split()[1])

    idx = 3
    positions = []
    while lines[idx].strip() != "velocities":
        positions.append([float(x) for x in lines[idx].split()])
        idx += 1

    idx += 1

    velocities = []
    while idx < len(lines):
        velocities.append([float(x) for x in lines[idx].split()])
        idx += 1

    return step, time_current, np.array(positions), np.array(velocities)
