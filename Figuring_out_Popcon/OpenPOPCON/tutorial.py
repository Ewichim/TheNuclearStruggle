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
# # OpenPOPCON: SPARC example, then FIRE H-mode
#
# A POPCON (plasma operating contour) picks an average density and temperature,
# estimates the losses and the fusion self-heating, and solves for the external
# (auxiliary) heating needed to hold that state steady:
#
# $$P_{aux} + P_{ohmic} + P_{fusion,heating} = P_{SOL} + P_{radiation}$$
#
# Doing this over a grid of density and temperature gives a contour map.
# Each point is an independent steady state, not a simulated discharge.
# $Q$ is total fusion power divided by (auxiliary + Ohmic) heating.
# H98 is a multiplier on the IPB98(y,2) confinement-time scaling.
#
# Workflow in OpenPOPCON:
#
# ```text
# input YAML + plot-settings YAML -> op.POPCON(...) -> run_POPCON() -> .output / .plot()
# ```
#
# Package docs: <https://github.com/hansec/OpenPOPCON#usage> (installed version 2.2.0).

# %% [markdown]
# ## Imports and parameters
#
# The input files live in `inputs/`. The H98 values and limits below are only
# used in the last two sections. The 30 MW heating cap, beta_N limit of 3 and
# inspection point (4.5e20 m^-3, 8 keV) are my own choices, not published FIRE
# limits.

# %%
import matplotlib.pyplot as plt
import numpy as np
import yaml
import openpopcon as op
from openpopcon.core import UNPHYSICAL_PLOT_CUTOFF

sparc_input_file = "inputs/upstream_SPARC/POPCON_input_example.yaml"
sparc_plot_file = "inputs/upstream_SPARC/plotsettings.yml"
fire_input_file = "inputs/fire_h_mode.yaml"
fire_plot_file = "inputs/plotsettings.yml"

confinement_factors = [0.9, 1.03, 1.15]  # H98 values for the scan
auxiliary_power_limit_MW = 30.0
normalized_beta_limit = 3.0
greenwald_fraction_limit = 1.0
sample_density_1e20_m3 = 4.5  # average electron density at the inspection point
sample_average_Ti_keV = 8.0  # volume-average ion temperature at the inspection point

# %% [markdown]
# ## 1. The supplied SPARC example
#
# Main input names in the YAML:
#
# | Name | Meaning |
# |---|---|
# | `R`, `a` | major and minor radius [m] |
# | `kappa`, `delta` | elongation and triangularity |
# | `I_P`, `B_0` | plasma current [MA] and field on axis [T] |
# | `scalinglaw`, `H_fac` | confinement scaling and its H factor |
# | `Nn`, `NTi` | number of density and temperature grid points |
# | `nmin_frac`, `nmax_frac` | density range as a fraction of the Greenwald density |
# | `Tmin_keV`, `Tmax_keV` | range of volume-average **ion** temperature [keV] |
#
# The example asks for parallel execution. `with_overrides(parallel=False)`
# runs it serially without editing the original file.

# %%
with open(sparc_input_file) as file:
    sparc_parameters = yaml.safe_load(file)
for key in ["R", "a", "kappa", "delta", "I_P", "B_0", "scalinglaw", "H_fac", "Nn", "NTi", "Tmin_keV", "Tmax_keV"]:
    print(key, "=", sparc_parameters[key])

sparc_settings = op.POPCON_settings(sparc_input_file).with_overrides(parallel=False)
sparc = op.POPCON(settings=sparc_settings, plotsettingsfile=sparc_plot_file)
sparc.run_POPCON()

# %% [markdown]
# Red lines are the required auxiliary power in MW and blue lines are $Q$.
# Grey shading marks points where the package found no valid solution.
# The first run is slower because Numba compiles the physics routines.

# %%
sparc.plot(show=False, names=["Paux", "Q"])
plt.show()

# %% [markdown]
# `sparc.output` is an xarray Dataset. `n_index` and `T_index` are grid
# positions; the physical values are in `n_e_20_avg` [1e20 m^-3] and `T_i_avg`
# [keV]. Other useful names: `Paux`, `Pfusion`, `Pohmic`, `Prad` [MW], `Q`,
# `tauE` [s] and `betaN`.

# %%
print(sparc.output[["Paux", "Pfusion", "Q"]])

# %% [markdown]
# ## 2. FIRE H-mode input
#
# `inputs/fire_h_mode.yaml` uses the same format with FIRE H-mode values from
# Meade et al. (2002), Table I: R = 2.14 m, a = 0.595 m, B = 10 T,
# Ip = 7.7 MA, H98 = 1.03, kappa = 1.85, delta = 0.7.
#
# The profiles are analytic:
#
# $$f(\rho)/f(0) = offset + (1-offset)(1-\rho^{alpha1})^{alpha2}$$
#
# with $\rho$ the normalised radius (0 at the core, 1 at the edge). The
# prefixes `j_`, `ne_`, `ni_`, `Ti_`, `Te_` set the current, density and
# temperature profiles. `Zeff_target = 1.5` is reached by adjusting argon
# (`impurity: 2`). The current profile, Ti = Te, argon and the profile edge
# values are my assumptions.

# %%
with open(fire_input_file) as file:
    fire_parameters = yaml.safe_load(file)
print(open(fire_input_file).read())

# %% [markdown]
# ### Check the setup
#
# `run_POPCON(setuponly=True)` builds the geometry and profiles without solving
# the grid. Left: a D-shaped sketch of the boundary from R, a, kappa and delta
# (not a real equilibrium). Right: the normalised profiles the package actually
# uses (profile id 1 = electron density, 3 = ion temperature). The printed
# peaking factor is central value / volume average.

# %%
fire = op.POPCON(settingsfile=fire_input_file, plotsettingsfile=fire_plot_file)
fire.run_POPCON(setuponly=True)

R0 = fire_parameters["R"]
a = fire_parameters["a"]
theta = np.linspace(0, 2 * np.pi, 300)
R_boundary = R0 + a * np.cos(theta + np.arcsin(fire_parameters["delta"]) * np.sin(theta))
Z_boundary = fire_parameters["kappa"] * a * np.sin(theta)

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
axes[0].plot(R_boundary, Z_boundary)
axes[0].plot(R0, 0, "+", label="magnetic axis")
axes[0].set(xlabel="R [m]", ylabel="Z [m]", title="FIRE plasma shape (sketch)")
axes[0].set_aspect("equal")
axes[0].legend()

rho = fire.algorithms.sqrtpsin
for profile_id, label in [(1, "electron density"), (3, "ion temperature")]:
    profile = fire.algorithms.get_profile(rho, profile_id)
    volume_average = fire.algorithms.volume_integral(rho, profile) / fire.algorithms.V
    axes[1].plot(rho, profile, label=label)
    print(f"{label}: peaking = {profile[0] / volume_average:.2f}")
axes[1].set(xlabel="normalised radius", ylabel="profile / central value", title="Profiles")
axes[1].legend()
fig.tight_layout()
plt.show()

# %% [markdown]
# ## 3. FIRE POPCON
#
# The density axis is set as a fraction of the Greenwald density
#
# $$n_G\,[10^{20}\,m^{-3}] = I_p\,[MA] / (\pi a^2\,[m^2]).$$
#
# OpenPOPCON uses volume-average density here, not line-average, so this is
# only a rough Greenwald fraction.

# %%
fire.run_POPCON()
fire.plot(show=False, names=["Paux", "Q"])
plt.show()

greenwald_density = fire_parameters["I_P"] / (np.pi * a**2)
print(f"n_G = {greenwald_density:.2f} x 10^20 m^-3")
print(f"inspection density / n_G = {sample_density_1e20_m3 / greenwald_density:.2f}")

# %% [markdown]
# ## 4. One point in detail
#
# `single_point` takes the density as a **Greenwald fraction** and the
# **volume-average ion temperature**. It prints the power balance and plots
# radial profiles at that point. Below it, I also pick the nearest point in the
# solved grid.
#
# OpenPOPCON's power terms: `Pconf = Wtot/tauE`, `Ploss = Pconf + Pbrems + Psynch`,
# and `Psol = Pconf - Pimprad`. So total heating = `Ploss` = `Psol + Prad`.

# %%
fire.single_point(sample_density_1e20_m3 / greenwald_density, sample_average_Ti_keV, show=False)
plt.show()

density_index = int(np.abs(fire.output.n_e_20_avg.values - sample_density_1e20_m3).argmin())
temperature_index = int(np.abs(fire.output.T_i_avg.values - sample_average_Ti_keV).argmin())
nearest_point = fire.output.isel(n_index=density_index, T_index=temperature_index)
print(nearest_point[["Paux", "Pfusion", "Pohmic", "Prad", "Q", "tauE", "betaN"]])

# %% [markdown]
# ## 5. Changing H98
#
# Same machine and grid, three values of H98. Each case gets a fresh model so
# no old results are reused. The table compares the same grid point in each
# case.

# %%
fig, axes = plt.subplots(1, len(confinement_factors), figsize=(15, 4))
for column, H98 in enumerate(confinement_factors):
    settings = op.POPCON_settings(fire_input_file).with_overrides(H_fac=H98)
    model = op.POPCON(settings=settings, plotsettingsfile=fire_plot_file)
    model.run_POPCON()
    model.plot(show=False, ax=axes[column], names=["Paux", "Q"], infobox=False,
               legend=False, title=f"H98 = {H98:.2f}")

    point = model.output.isel(n_index=density_index, T_index=temperature_index)
    print(f"H98 = {H98:.2f}: n = {float(point.n_e_20_avg):.2f}e20 m^-3, Ti = {float(point.T_i_avg):.2f} keV, "
          f"Paux = {float(point.Paux):.1f} MW, Pfusion = {float(point.Pfusion):.1f} MW, Q = {float(point.Q):.2f}")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## 6. Simple operating limits
#
# Green shading marks points that satisfy all of:
#
# - a valid solution (the package puts a huge placeholder value in `Paux` at failed points)
# - 0 < `Paux` <= 30 MW (`Paux = 0` means fusion heating alone is more than enough)
# - `betaN` <= 3 (dashed purple line); `betaN` is already in the usual percent units
# - n / n_G <= 1 (dotted black line)
#
# These are rough checks. They say nothing about H-mode access, divertor heat
# loads, pulse length or full MHD stability.

# %%
output = fire.output
valid = np.isfinite(output.Paux) & (output.Paux < UNPHYSICAL_PLOT_CUTOFF)
allowed = (
    valid
    & (output.Paux > 0)
    & (output.Paux <= auxiliary_power_limit_MW)
    & (output.betaN <= normalized_beta_limit)
    & (output.n_G_frac <= greenwald_fraction_limit)
)

fig, ax = plt.subplots(figsize=(9, 6))
ax.contourf(output.T_i_avg, output.n_e_20_avg, allowed.astype(int),
            levels=[0.5, 1.5], colors=["palegreen"], alpha=0.7)
fire.plot(show=False, ax=ax, names=["Paux", "Q"], infobox=False, title="FIRE: points meeting the simple limits")
beta_line = ax.contour(output.T_i_avg, output.n_e_20_avg, output.betaN,
                       levels=[normalized_beta_limit], colors="purple", linestyles="--")
ax.clabel(beta_line, fmt="beta_N = %.1f")
ax.axhline(greenwald_density * greenwald_fraction_limit, color="black", linestyle=":", label="Greenwald limit")
ax.legend(loc="upper left", fontsize=8)
plt.show()

print("grid points:", int(output.Paux.size))
print("valid points:", int(valid.sum()))
print("points meeting the limits:", int(allowed.sum()))
