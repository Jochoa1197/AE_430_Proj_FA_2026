"""
AE 430 turbojet burner Cantera calculation.

"""

import numpy as np
import cantera as ct


# Inputs from the current group table
mechanism = "diesel.xml"
phase_name = "gas"
f_stoich = 0.0675
f = 0.0222
phi = f / f_stoich
Tt3 = 696.4
pt3 = 862304.0
pi_b = 0.98
pt4 = pi_b * pt3
M3 = 0.35
mdot3 = 518.8
Ab = 6.718
lb = 0.20
CO_limit = 0.0002


gas = ct.Solution(mechanism, phase_name)
n_species = gas.n_species
Y = np.zeros(n_species)

i_o2 = gas.species_index("O2")
i_n2 = gas.species_index("N2")
i_fuel_1 = gas.species_index("C12H24-1")
i_fuel_2 = gas.species_index("C12H24-2")
i_co = gas.species_index("CO")

# Match the fuel/air mass-fraction setup in the supplied script.
Y[i_n2] = (1 - f) * (3.76 * 28.0 / (3.76 * 28.0 + 32.0))
Y[i_o2] = (1 - f) * (32.0 / (3.76 * 28.0 + 32.0))
Y[i_fuel_1] = f
Y[i_fuel_2] = 0.0


# Equilibrate the burner at constant total enthalpy and pressure.
gas.TPY = Tt3, pt3, Y
gas.equilibrate("HP")
Tt4_cantera = gas.T
X_CO = gas.X[i_co]


# Residence-time check using the burner geometry used in the report.
rho4 = gas.density
tau_res = rho4 * Ab * lb / mdot3


print("\nAE 430 Turbojet Burner Cantera Results")
print("--------------------------------------")
print(f"Fuel-to-air ratio, f       = {f:.6f}")
print(f"Equivalence ratio, phi     = {phi:.6f}")
print(f"Burner inlet Tt3           = {Tt3:.3f} K")
print(f"Burner inlet pt3           = {pt3:.3f} Pa")
print(f"Burner exit pt4            = {pt4:.3f} Pa")
print(f"Cantera equilibrium Tt4    = {Tt4_cantera:.3f} K")
print(f"CO mole fraction, X_CO     = {X_CO:.8e}")
print(f"Burner exit density        = {rho4:.6f} kg/m^3")
print(f"Residence time             = {tau_res:.6f} s")
print(f"CO constraint satisfied    = {X_CO <= CO_limit}")
print(f"Residence constraint met   = {tau_res >= 0.005}")

if X_CO > CO_limit:
    print("WARNING: The selected fuel-to-air ratio exceeds the CO limit.")
if tau_res < 0.005:
    print("WARNING: The selected burner length does not meet the residence-time limit.")

