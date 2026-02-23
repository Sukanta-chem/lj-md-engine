import numpy as np

# constants
kB = 0.0083144621       # kJ/mol/K
NA = 6.02214076e23
amu_to_kg = 1.66053906660e-27
angstrom_to_m = 1e-10

def compute_time_unit(sigma, epsilon, mass):
    sigma_m = sigma * angstrom_to_m
    mass_kg = mass * amu_to_kg
    epsilon_J = (epsilon * 1000.0) / NA

    tau_seconds = sigma_m * np.sqrt(mass_kg / epsilon_J)
    tau_fs = tau_seconds * 1e15

    return tau_fs

def length_to_reduced(r, sigma):
    return r / sigma

def temperature_to_reduced(T, epsilon):
    return (kB * T) / epsilon

def time_to_reduced(dt_fs, tau_fs):
    return dt_fs / tau_fs

def length_to_real(r_reduced, sigma):
    return r_reduced * sigma


def temperature_to_real(T_reduced, epsilon):
    return (epsilon / kB) * T_reduced


def energy_to_real(E_reduced, epsilon):
    return E_reduced * epsilon


def time_to_real(t_reduced, tau_fs):
    return t_reduced * tau_fs
