def read_input(filename):
    params = {}
    with open(filename, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            key, value = line.split()
            try:
                params[key] = int(value)
                continue
            except ValueError:
                pass
            try:
                params[key] = float(value)
                continue
            except ValueError:
                pass
            params[key] = value
    return params

def write_xyz(filename, positions, lbox, step):
    natom = len(positions)

    with open(filename, "a") as f:
        f.write(f"{natom}\n")
        f.write(f"Step {step} Lbox {lbox}\n")
        for pos in positions:
            f.write(f"Ar {pos[0]} {pos[1]} {pos[2]}\n")
