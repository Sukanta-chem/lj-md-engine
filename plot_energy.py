import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("energy.dat")

energy = data[:, 0]
temperature = data[:, 1]

plt.figure()
plt.plot(energy)
plt.xlabel("Step")
plt.ylabel("Total Energy")
plt.title("NVE Energy Conservation")
plt.tight_layout()
plt.savefig("energy.png")
plt.show()

plt.figure()
plt.plot(temperature)
plt.xlabel("Step")
plt.ylabel("Temperature")
plt.title("NVE Temperature Fluctuation")
plt.tight_layout()
plt.savefig("temperature.png")
plt.show()
