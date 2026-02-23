from md.lattice import build_fcc

natom = 256
density = 0.8442   # typical LJ liquid density

positions, lbox = build_fcc(natom, density)

print("Box length:", lbox)
print("Number of atoms:", len(positions))
print("Min position:", positions.min())
print("Max position:", positions.max())
