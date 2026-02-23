import numpy as np
import matplotlib.pyplot as plt

# Load data (skip header line)
data = np.loadtxt("energy.dat", comments="#")
time = data[:, 0]
energy = data[:, 1]
temperature = data[:, 2]

#Energy Plot 
plt.figure()
plt.plot(time, energy)
plt.xlabel("Time (fs)")
plt.ylabel("Total Energy (kJ/mol)")
plt.title("NVE Energy Conservation")
plt.tight_layout()
plt.savefig("energy.png")
plt.show()

#Temperature Plot
plt.figure()
plt.plot(time, temperature)
plt.xlabel("Time (fs)")
plt.ylabel("Temperature (K)")
plt.title("NVE Temperature Fluctuation")
plt.tight_layout()
plt.savefig("temperature.png")
plt.show()

#Diagnostics 
print("Mean energy (kJ/mol):", np.mean(energy))
print("Energy std dev (kJ/mol):", np.std(energy))
print("Relative fluctuation:", np.std(energy) / abs(np.mean(energy)))
