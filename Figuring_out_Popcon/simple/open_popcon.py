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
# > **Note:** this notebook is just me chatting with AI to see how OpenPOPCON
# > works. It is not part of a graded assignment.
#
# # FIRE auxiliary power with OpenPOPCON
#
# A POPCON is a map of steady plasma states. At each volume-average density
# and temperature, OpenPOPCON solves the power balance for the auxiliary
# heating needed to hold the plasma there:
#
# $$P_{\rm aux} + P_{\rm ohmic} + P_{\rm fusion,heating}
#   = P_{\rm SOL} + P_{\rm radiation}$$
#
# Assumptions: Ti = Te, D-T 50/50 fuel, H98y2 confinement, helium fixed at
# 2.5% and argon adjusted so that Zeff = 1.5 at 10 keV.

# %%
import matplotlib.pyplot as plt
import numpy as np
import openpopcon as op
from openpopcon.core import UNPHYSICAL_PLOT_CUTOFF

# %% [markdown]
# ## Inputs
# FIRE H-mode machine values. OpenPOPCON uses a single elongation and
# triangularity, so I use the areal elongation (1.85) and the separatrix
# triangularity (0.7).
#
# OpenPOPCON takes density as a fraction of the Greenwald density,
# $n_G = I_p / (\pi a^2)$ in $10^{20}$ m$^{-3}$ (I_p in MA, a in m), so the
# density range is converted below.
#
# Profiles follow $f(\rho)/f(0) = o + (1-o)(1-\rho^{\alpha_1})^{\alpha_2}$
# and are rescaled so their volume averages match each scan point.

# %%
major_radius_m = 2.14
minor_radius_m = 0.595
magnetic_field_T = 10.0
plasma_current_MA = 7.7
elongation = 1.85
triangularity = 0.7
H98 = 1.03

density_min_1e20_m3 = 1.5
density_max_1e20_m3 = 7.5
density_points = 31
temperature_min_keV = 2.0
temperature_max_keV = 18.0
temperature_points = 33
contour_levels_MW = [0, 5, 10, 20, 30, 50, 75, 100]

greenwald_density_1e20_m3 = plasma_current_MA / (np.pi * minor_radius_m**2)
print(f"Greenwald density = {greenwald_density_1e20_m3:.2f} x 10^20 m^-3")

parameters = {
    "name": "FIRE_simple",
    "R": major_radius_m,
    "a": minor_radius_m,
    "kappa": elongation,
    "delta": triangularity,
    "I_P": plasma_current_MA,
    "B_0": magnetic_field_T,
    "fuel": 2,                  # equal D-T mixture
    "tipeak_over_tepeak": 1.0,
    # number fractions n/n_e, order: He, Ne, Ar, Kr, Xe, W
    "impurityfractions": [0.025, 0.0, 0.0, 0.0, 0.0, 0.0],
    "Zeff_target": 1.5,
    "impurity": 2,              # adjust argon to hit Zeff_target
    "scalinglaw": "H98y2",
    "H_fac": H98,
    "nr": 100,                  # radial points for profile integrals
    "gfilename": "",            # empty = analytic geometry
    "profsfilename": "",        # empty = analytic profiles
    "j_alpha1": 2.0,
    "j_alpha2": 3.0,
    "j_offset": 0.01,
    "ne_alpha1": 2.0,
    "ne_alpha2": 0.1,           # n(0)/<n> about 1.1
    "ne_offset": 0.0,
    "ni_alpha1": 2.0,
    "ni_alpha2": 0.1,
    "ni_offset": 0.0,
    "Ti_alpha1": 2.0,
    "Ti_alpha2": 1.58,          # T(0)/<T> about 2.5
    "Ti_offset": 0.02,          # small edge temperature
    "Te_alpha1": 2.0,
    "Te_alpha2": 1.58,
    "Te_offset": 0.02,
    "Nn": density_points,
    "NTi": temperature_points,
    "nmin_frac": density_min_1e20_m3 / greenwald_density_1e20_m3,
    "nmax_frac": density_max_1e20_m3 / greenwald_density_1e20_m3,
    "Tmin_keV": temperature_min_keV,
    "Tmax_keV": temperature_max_keV,
    "resistivity_model": "Jardin",
    "verbosity": 0,
    "parallel": False,
}

# %% [markdown]
# ## Plasma shape check
# Simple D-shaped boundary: $R = R_0 + a\cos(\theta + \arcsin\delta \sin\theta)$,
# $Z = \kappa a \sin\theta$. Just a sketch, not a solved equilibrium.

# %%
theta = np.linspace(0, 2 * np.pi, 200)
R = major_radius_m + minor_radius_m * np.cos(theta + np.arcsin(triangularity) * np.sin(theta))
Z = elongation * minor_radius_m * np.sin(theta)

fig, ax = plt.subplots(figsize=(4, 5))
ax.plot(R, Z)
ax.plot(major_radius_m, 0, "+")
ax.set(xlabel="R [m]", ylabel="Z [m]", title="FIRE plasma boundary (sketch)")
ax.set_aspect("equal")
plt.show()

# %% [markdown]
# ## Run OpenPOPCON
# `POPCON_settings` turns the dictionary into package settings (and sets the
# argon fraction). `run_POPCON()` solves every density/temperature point.
# The first run can be slow because of Numba compilation.

# %%
settings = op.POPCON_settings(data=parameters)
model = op.POPCON(settings=settings)
model.run_POPCON()

# %% [markdown]
# ## Auxiliary power contours
# `Paux` is in MW. Failed points (marked with a large number by the package)
# and points that need zero or negative heating are masked (white). No
# operating limits are applied here.

# %%
temperature_keV = model.output.T_e_avg.values
density_1e20_m3 = model.output.n_e_20_avg.values
# rows = density (y), columns = temperature (x)
power_MW = model.output.Paux.transpose("n_index", "T_index").values
power_MW = np.ma.masked_where(
    ~np.isfinite(power_MW) | (power_MW <= 0) | (power_MW >= UNPHYSICAL_PLOT_CUTOFF), power_MW)

fig, ax = plt.subplots(figsize=(7, 5))
contours = ax.contour(temperature_keV, density_1e20_m3, power_MW,
                      levels=contour_levels_MW, colors="black")
ax.clabel(contours, fmt="%g MW")
ax.set(xlabel="Average electron temperature [keV]",
       ylabel=r"Average electron density [$10^{20}$ m$^{-3}$]",
       title="FIRE - OpenPOPCON auxiliary power")
fig.tight_layout()
plt.show()
