import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("energy.dat", comments="#")

time = data[:, 0]
total = data[:, 1]
kinetic = data[:, 2]
potential = data[:, 3]
temperature = data[:, 4]

#Energy Components
plt.figure()
plt.plot(time, total, label="Total Energy")
plt.plot(time, kinetic, label="Kinetic Energy")
plt.plot(time, potential, label="Potential Energy")
plt.xlabel("Time (fs)")
plt.ylabel("Energy (kJ/mol)")
plt.legend()
plt.tight_layout()
plt.savefig("energy_components.png")
plt.show()

#Temperature
plt.figure()
plt.plot(time, temperature)
plt.xlabel("Time (fs)")
plt.ylabel("Temperature (K)")
plt.tight_layout()
plt.savefig("temperature.png")
plt.show()

#Diagnostics
print("Mean total energy:", np.mean(total))
print("Std total energy:", np.std(total))
print("Relative fluctuation:", np.std(total)/abs(np.mean(total)))
