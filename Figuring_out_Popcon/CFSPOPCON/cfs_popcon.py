# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.6
#   kernelspec:
#     display_name: Python (ZClass)
#     language: python
#     name: zclass
# ---

# %% [markdown]
# **Note:** this notebook is just me chatting with AI to see how CFSPOPCON
# works. It is not part of a graded assignment.
#
# # CFSPOPCON: first POPCON (SPARC example)
#
# Based on the official tutorial
# [Creating your first POPCON](https://cfspopcon.readthedocs.io/en/stable/doc_sources/getting_started.html)
# (CFS, MIT license in `LICENSE`). The SPARC input files in `example_cases/SPARC_PRD/`
# are from cfspopcon v9.0.1.
#
# A POPCON (Plasma OPerating CONtour) is a map over volume-averaged electron
# density $\bar n_e$ and temperature $\bar T_e$. At every grid point CFSPOPCON
# assumes a steady state and works backwards: from $n$ and $T$ it gets the
# stored energy $W$, the confinement time $\tau_E$ from a scaling law, and then
# the heating power needed to hold that point,
#
# $$P_{loss} = \frac{W}{\tau_E}, \qquad P_{aux} = P_{loss} - P_\alpha - P_{ohmic} + P_{rad},$$
#
# with fusion gain $Q = P_{fusion} / P_{aux}$.
#
# Run with the **Python (ZClass)** kernel from this folder.

# %%
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

import cfspopcon
from cfspopcon.unit_handling import ureg

# %% [markdown]
# ## Atomic data
#
# Impurity radiation (He, O, W, Xe, Ar) uses OpenADAS rate tables prepared by
# RADAS. They are already in `radas_dir/output/`. If they are missing, make them
# once (needs internet) with:
#
# ```bash
# conda activate ZClass
# radas --config radas_config_sparc.yaml --directory radas_dir \
#     --species helium --species oxygen --species tungsten --species xenon --species argon
# ```

# %%
for species in ["helium", "oxygen", "tungsten", "xenon", "argon"]:
    table_file = Path("radas_dir/output") / f"{species}.nc"
    print(table_file, "found" if table_file.exists() else "MISSING")

# %% [markdown]
# ## Read the case
#
# `read_case` reads `example_cases/SPARC_PRD/input.yaml` and returns:
#
# - `input_parameters`: machine and plasma inputs, converted to default units
#   (e.g. temperatures in keV). The `grids` entry becomes the $n_e$ and $T_e$ scan.
# - `algorithm`: the list of calculation steps to run, in order.
# - `points`: rules for picking special points (here `PRD`, the max-Q point).
# - `plots`: plot settings.
#
# `validate_inputs` checks that every input the algorithm needs is defined.

# %%
input_parameters, algorithm, points, plots = cfspopcon.read_case("example_cases/SPARC_PRD")
algorithm.validate_inputs(input_parameters)

# %% [markdown]
# For example, if we delete the major radius, the check lists it as missing:

# %%
incomplete_input_parameters = input_parameters.copy()
del incomplete_input_parameters["major_radius"]
algorithm.validate_inputs(incomplete_input_parameters, raise_error_on_missing_inputs=False);

# %% [markdown]
# The inputs go into an `xarray.Dataset`, which works like a dictionary of
# labelled arrays with units.

# %%
dataset = xr.Dataset(input_parameters)
dataset

# %% [markdown]
# ## Plasma shape
#
# Quick check of the machine size, using the usual shaped-plasma boundary
#
# $$R = R_0 + a\cos(\theta + \arcsin\delta\,\sin\theta), \qquad Z = \kappa a \sin\theta$$
#
# with $a = R_0 \epsilon$. This is a prescribed shape, not a solved equilibrium.

# %%
major_radius_m = input_parameters["major_radius"].to(ureg.m).magnitude
minor_radius_m = major_radius_m * input_parameters["inverse_aspect_ratio"].magnitude
elongation = (input_parameters["areal_elongation"] * input_parameters["elongation_ratio_sep_to_areal"]).magnitude
triangularity = (input_parameters["triangularity_psi95"] * input_parameters["triangularity_ratio_sep_to_psi95"]).magnitude

theta = np.linspace(0, 2 * np.pi, 200)
R = major_radius_m + minor_radius_m * np.cos(theta + np.arcsin(triangularity) * np.sin(theta))
Z = elongation * minor_radius_m * np.sin(theta)

fig, ax = plt.subplots(figsize=(4, 5))
ax.plot(R, Z)
ax.plot(major_radius_m, 0, "+")
ax.set(xlabel="R [m]", ylabel="Z [m]", title="SPARC plasma boundary")
ax.set_aspect("equal")
plt.show()

print(f"R0 = {major_radius_m:.2f} m, a = {minor_radius_m:.2f} m, kappa = {elongation:.2f}, delta = {triangularity:.2f}")

# %% [markdown]
# ## Run the POPCON
#
# `update_dataset` runs each calculation step and writes its results back into
# the dataset. Every grid point is an independent steady-state solution.

# %%
dataset = algorithm.update_dataset(dataset)
dataset

# %% [markdown]
# ## Plot
#
# `plot_popcon.yaml` sets what is plotted. The colour fill is $Q$, shown only
# where the point is allowed:
#
# 1. $Q > 1$
# 2. $P_{SOL} > P_{LH}$ (needed because the ITER98y2 H-mode scaling is used)
# 3. $P_{aux} > 0$ (ohmic heating cannot be turned off)
# 4. $\bar n_e < 0.9\, n_{Greenwald}$ (density limit)
# 5. $P_{fusion} < 140$ MW (neutron load on the magnets)
#
# Contour lines show other quantities across the map, and the marker is the
# `PRD` point (max $Q$ inside the allowed region).

# %%
plot_style = cfspopcon.read_plot_style("example_cases/SPARC_PRD/plot_popcon.yaml")
cfspopcon.plotting.make_plot(dataset, plot_style, points=points, title="SPARC POPCON", save_name=None)
plt.show()

# %% [markdown]
# The same results can be remapped to use auxiliary heating power on one axis.
# The allowed region shrinks a bit because the remap is done on a coarse,
# masked grid.

# %%
remapped_style = cfspopcon.read_plot_style("example_cases/SPARC_PRD/plot_remapped.yaml")
cfspopcon.plotting.make_plot(dataset, remapped_style, points=points, title="SPARC POPCON (remapped)", save_name=None)
plt.show()

# %% [markdown]
# ## Look at one point
#
# Build a mask from the `PRD` rules, then find the grid point with the largest
# $Q$ inside it.

# %%
point_params = points["PRD"]
mask = cfspopcon.shaping_and_selection.build_mask_from_dict(dataset, point_params)

dataset.Q.where(mask).plot()
plt.show()

# %%
point_indices = cfspopcon.shaping_and_selection.find_coords_of_maximum(dataset.Q, mask=mask)
point = dataset.isel(point_indices)

# .data keeps the pint units attached, so they print with the number
print("Q =", point["Q"].data)
print("n_e average =", point["average_electron_density"].pint.to("m^-3").data)
print("T_e average =", point["average_electron_temp"].pint.to(ureg.keV).data)
print("P_fusion =", point["P_fusion"].pint.to(ureg.MW).data)
print("P_aux launched =", point["P_auxiliary_launched"].pint.to(ureg.MW).data)
print("P_SOL =", point["power_crossing_separatrix"].pint.to(ureg.MW).data)

# %% [markdown]
# The point also stores the assumed radial temperature profile:

# %%
point.electron_temp_profile.pint.to(ureg.keV).plot()
plt.show()

# %% [markdown]
# The same case can be run from a terminal with
# `popcon example_cases/SPARC_PRD --show` (after `conda activate ZClass`).
