# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#   kernelspec:
#     display_name: Python (ZClass)
#     language: python
#     name: zclass
# ---

# %% [markdown]
# > **Note:** this notebook is just me chatting with AI to see how CFSPOPCON
# > works. It is not part of a graded assignment.
#
# # FIRE auxiliary power with CFSPOPCON
#
# A POPCON is a map of steady plasma states. At each volume-average density
# and temperature we ask: how much external (auxiliary) heating is needed to
# hold the plasma there?
#
# $$P_{\rm aux} = P_{\rm in} - P_\alpha - P_{\rm ohmic}$$
#
# where $P_{\rm in} = W/\tau_E$ is the total loss power (including radiation),
# $P_\alpha$ is alpha heating and $P_{\rm ohmic}$ is resistive heating.
#
# Assumptions: Ti = Te, D-T 50/50 fuel, ITER98y2 confinement, and fixed
# impurity charges (He 2+, Ar 18+) instead of RADAS atomic tables.

# %%
import cfspopcon as cfs
from cfspopcon.unit_handling import ureg
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

# %% [markdown]
# ## Inputs
# FIRE H-mode machine values. Impurity fractions are number fractions
# (n_impurity / n_e) and are my own teaching choices.

# %%
major_radius = 2.14 * ureg.m
minor_radius = 0.595 * ureg.m
magnetic_field = 10.0 * ureg.T
plasma_current = 7.7 * ureg.MA
areal_elongation = 1.85
separatrix_elongation = 2.0
triangularity_95 = 0.47
separatrix_triangularity = 0.7
density_peaking = 1.1       # central / average density
temperature_peaking = 2.5   # central / average temperature
H98 = 1.03                  # confinement multiplier on ITER98y2
helium_fraction = 0.025     # n_He / n_e
argon_fraction = 0.0015     # n_Ar / n_e

# Scan: 31 densities x 33 temperatures
density_1e20_m3 = np.linspace(1.5, 7.5, 31)
temperature_keV = np.linspace(2.0, 18.0, 33)
contour_levels_MW = [0, 5, 10, 20, 30, 50, 75, 100]

# %% [markdown]
# ## Plasma shape check
# Simple D-shaped boundary from R, a, elongation and triangularity:
# $R = R_0 + a\cos(\theta + \arcsin\delta \sin\theta)$, $Z = \kappa a \sin\theta$.
# This is just a sketch, not a solved equilibrium.

# %%
R0 = major_radius.magnitude
a = minor_radius.magnitude
theta = np.linspace(0, 2 * np.pi, 200)
R = R0 + a * np.cos(theta + np.arcsin(separatrix_triangularity) * np.sin(theta))
Z = separatrix_elongation * a * np.sin(theta)

fig, ax = plt.subplots(figsize=(4, 5))
ax.plot(R, Z)
ax.plot(R0, 0, "+")
ax.set(xlabel="R [m]", ylabel="Z [m]", title="FIRE plasma boundary (sketch)")
ax.set_aspect("equal")
plt.show()

# %% [markdown]
# ## Build the input dataset
# Charge neutrality with He (Z=2) and Ar (Z=18) sets the fuel fraction and
# effective charge:
#
# $$\frac{n_{\rm fuel}}{n_e} = 1 - 2c_{\rm He} - 18c_{\rm Ar}, \qquad
# Z_{\rm eff} = 1 + 2(2-1)c_{\rm He} + 18(18-1)c_{\rm Ar}$$
#
# Giving density and temperature different dimension names makes xarray
# build the full 2D grid automatically.

# %%
electron_density = xr.DataArray(density_1e20_m3, dims="density") * ureg.n20
electron_temperature = xr.DataArray(temperature_keV, dims="temperature") * ureg.keV

fuel_fraction = 1.0 - 2 * helium_fraction - 18 * argon_fraction
effective_charge = 1.0 + 2 * (2 - 1) * helium_fraction + 18 * (18 - 1) * argon_fraction
print(f"n_fuel/n_e = {fuel_fraction:.3f}, Zeff = {effective_charge:.3f}")

inputs = xr.Dataset({
    "major_radius": major_radius,
    "minor_radius": minor_radius,
    "inverse_aspect_ratio": minor_radius / major_radius,
    "magnetic_field_on_axis": magnetic_field,
    "plasma_current": plasma_current,
    "areal_elongation": areal_elongation,
    "separatrix_elongation": separatrix_elongation,
    "triangularity_psi95": triangularity_95,
    "separatrix_triangularity": separatrix_triangularity,
    "average_electron_density": electron_density,
    "average_electron_temp": electron_temperature,
    "average_ion_temp": electron_temperature,
    "average_ion_density": fuel_fraction * electron_density,
    "summed_impurity_density": (helium_fraction + argon_fraction) * electron_density,
    "dilution": fuel_fraction,
    "z_effective": effective_charge,
    "fusion_reaction": "DTFusionBoschHale",
    "heavier_fuel_species_fraction": 0.5,   # half the fuel ions are tritium
    "electron_density_peaking": density_peaking,
    "ion_density_peaking": density_peaking,
    "temperature_peaking": temperature_peaking,
    "energy_confinement_scaling": "ITER98y2",
    "confinement_time_scalar": H98,
})

# %% [markdown]
# ## Run the CFSPOPCON calculation steps
# Each named step reads variables from the dataset and adds its results.
# Roughly: geometry and stored energy -> solve the confinement scaling for
# $P_{\rm in}$ -> profiles -> Ohmic heating -> fusion power.

# %%
calculation_steps = [
    # geometry, stored energy, and the power needed to match tau_E
    "calc_plasma_volume",
    "calc_f_shaping_for_qstar",
    "calc_q_star_from_plasma_current",
    "calc_average_ion_mass",
    "calc_plasma_stored_energy",
    "read_confinement_scalings",
    "solve_energy_confinement_scaling_for_input_power",
    # radial profiles and bootstrap current
    "define_radial_grid",
    "calc_analytic_profiles",
    "calc_beta_poloidal",
    "calc_bootstrap_fraction",
    # Ohmic heating from the inductive current
    "calc_inductive_plasma_current",
    "calc_Spitzer_loop_resistivity",
    "calc_resistivity_trapped_enhancement",
    "calc_neoclassical_loop_resistivity",
    "calc_loop_voltage",
    "calc_ohmic_power",
    # fusion and alpha power
    "calc_fusion_power",
]

cfs.discover_builtin_algorithms()
results = inputs.copy()
for step in calculation_steps:
    results = cfs.registry[step].update_dataset(results)

# %% [markdown]
# ## Auxiliary power contours
# Negative $P_{\rm aux}$ means the plasma has more self-heating than it
# needs, so those points are masked (white). No operating limits
# (density limit, beta limit, L-H threshold) are applied here.

# %%
auxiliary_power = results.P_in - results.P_alpha - results.P_ohmic
# rows = density (y), columns = temperature (x)
power_MW = auxiliary_power.pint.to("MW").pint.dequantify().transpose("density", "temperature").values
power_MW = np.ma.masked_where(~np.isfinite(power_MW) | (power_MW < 0), power_MW)

fig, ax = plt.subplots(figsize=(7, 5))
contours = ax.contour(temperature_keV, density_1e20_m3, power_MW,
                      levels=contour_levels_MW, colors="black")
ax.clabel(contours, fmt="%g MW")
ax.set(xlabel="Average electron temperature [keV]",
       ylabel=r"Average electron density [$10^{20}$ m$^{-3}$]",
       title="FIRE - CFSPOPCON auxiliary power")
fig.tight_layout()
plt.show()
