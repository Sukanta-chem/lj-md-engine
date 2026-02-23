def write_xyz(filename, positions, lbox, step):
    natom = len(positions)

    with open(filename, "a") as f:
        f.write(f"{natom}\n")
        f.write(f"Step {step} Lbox {lbox}\n")
        for pos in positions:
            f.write(f"Ar {pos[0]} {pos[1]} {pos[2]}\n")
