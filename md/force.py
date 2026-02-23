import numpy as np

def minimum_image(rij, lbox):
    #Apply minimum image convention to distance vector.
    return rij - lbox * np.round(rij / lbox)
