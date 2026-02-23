import numpy as np

def build_fcc(natom, density):
    # number of unit cells per side
    ncell = int(round((natom / 4) ** (1/3)))
    if 4 * ncell**3 != natom:
        raise ValueError("natom must be 4*n^3 for FCC")

    # compute box length from density
    volume = natom / density
    lbox = volume ** (1/3)

    # lattice spacing
    a = lbox / ncell

    positions = []

    # basis vectors of FCC
    basis = np.array([
        [0, 0, 0],
        [0, 0.5, 0.5],
        [0.5, 0, 0.5],
        [0.5, 0.5, 0]
    ])

    for i in range(ncell):
        for j in range(ncell):
            for k in range(ncell):
                cell_origin = np.array([i, j, k]) * a
                for b in basis:
                    positions.append(cell_origin + b * a)

    positions = np.array(positions)

    return positions, lbox

def build_fcc_from_lbox(natom, lbox):
    #Build FCC lattice given box length.
    ncell = int(round((natom / 4) ** (1/3)))
    if 4 * ncell**3 != natom:
        raise ValueError("natom must be 4*n^3 for FCC")

    a = lbox / ncell

    positions = []

    basis = np.array([
        [0, 0, 0],
        [0, 0.5, 0.5],
        [0.5, 0, 0.5],
        [0.5, 0.5, 0]
    ])

    for i in range(ncell):
        for j in range(ncell):
            for k in range(ncell):
                cell_origin = np.array([i, j, k]) * a
                for b in basis:
                    positions.append(cell_origin + b * a)

    return np.array(positions)
