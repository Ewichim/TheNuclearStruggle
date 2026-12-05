# ---
# jupyter:
#   kernelspec:
#     display_name: Python (ZClass)
#     language: python
#     name: zclass
# ---

# %% [markdown]
# **Note:** this notebook is just me chatting with AI to see how a POPCON
# works. It is not part of a graded assignment.

# %% [markdown]
# # Simple POPCON: uniform D–T plasma
#
# A POPCON (Plasma OPerating CONtour) plot shows, for every density and
# temperature, how much external heating is needed to hold the plasma
# in steady state. This version uses only NumPy:
#
# - uniform density and temperature (no profiles), $T_e = T_i$, $n_i = n_e$
# - pure D–T, no impurities ($Z_{eff} = 1$)
# - IPB98(y,2) H-mode confinement scaling for the energy confinement time
#
# The inputs are an ITER-like machine. The 120 MW heating limit, 500 MW
# fusion limit and beta limit are illustrative.

# %%
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# %% [markdown]
# ## Inputs
#
# Machine size, field, current and the scan ranges. Change these and rerun.

# %%
major_radius_m = 6.2
minor_radius_m = 2.0
elongation = 1.7
toroidal_field_T = 5.3
plasma_current_MA = 15.0
H98 = 1.0                    # confinement multiplier on IPB98(y,2)
deuterium_fraction = 0.5     # n_D / n_e; the rest is tritium
coulomb_logarithm = 17.0
ohmic_heating = True

# Scenario limits drawn on the plot
auxiliary_ceiling_MW = 120.0
fusion_boundary_MW = 500.0
greenwald_fraction_limit = 1.0
beta_N_limit = 2.5

# Scan grid
temperature_keV = np.linspace(3.0, 25.0, 241)
density_m3 = np.linspace(0.2e20, 1.5e20, 221)

# Contour levels
fusion_levels_MW = [100, 250, 1000, 2000]   # 500 MW is drawn as the boundary
auxiliary_levels_MW = [10, 30, 60]          # 120 MW is drawn as the boundary
Q_levels = [1, 5, 10, 20, 50]

KEV_TO_J = 1.602176634e-16
MEV_TO_J = 1.602176634e-13
MU0 = 4 * np.pi * 1e-7   # H/m
Z_EFF = 1.0

# %% [markdown]
# ## Geometry
#
# The plasma is an elliptical torus with horizontal radius $a$ and vertical
# radius $\kappa a$:
#
# $$A = \pi \kappa a^2, \qquad V = 2\pi R A, \qquad S = 2\pi R \cdot (\text{ellipse perimeter})$$
#
# The ellipse perimeter has no simple closed form, so it is integrated numerically.

# %%
vertical_radius_m = elongation * minor_radius_m
angle = np.linspace(0, np.pi / 2, 4097)
arc_length_m = np.sqrt(minor_radius_m**2 * np.sin(angle)**2
                       + vertical_radius_m**2 * np.cos(angle)**2)
perimeter_m = 4 * np.trapezoid(arc_length_m, angle)

cross_section_m2 = np.pi * elongation * minor_radius_m**2
volume_m3 = 2 * np.pi * major_radius_m * cross_section_m2
surface_m2 = 2 * np.pi * major_radius_m * perimeter_m
inverse_aspect_ratio = minor_radius_m / major_radius_m

print(f"Cross section = {cross_section_m2:.2f} m^2")
print(f"Volume        = {volume_m3:.1f} m^3")
print(f"Surface       = {surface_m2:.1f} m^2")

# %% [markdown]
# Setup check: the plasma cross section used for the volume and surface area.

# %%
theta = np.linspace(0, 2 * np.pi, 401)
fig, ax = plt.subplots(figsize=(7, 6))
ax.fill(major_radius_m + minor_radius_m * np.cos(theta), vertical_radius_m * np.sin(theta),
        color="#d9e9f4", edgecolor="#2166a5", linewidth=2)
ax.axvline(0, color="gray", linestyle="--", label="Torus axis")
ax.plot(major_radius_m, 0, "k+", markersize=12)
ax.text(major_radius_m, -0.5, f"R = {major_radius_m:g} m, a = {minor_radius_m:g} m, "
        f"κ = {elongation:g}", ha="center")
ax.set(xlabel="R [m]", ylabel="z [m]", title="Plasma cross section (elliptical)")
ax.set_aspect("equal")
ax.set_xlim(-0.5, major_radius_m + minor_radius_m + 0.8)
ax.grid(alpha=0.2)
ax.legend(loc="lower left")
plt.show()

# %% [markdown]
# ## D–T reactivity
#
# The Bosch–Hale (1992) fit gives $\langle\sigma v\rangle(T)$, valid from 0.2 to 100 keV.
# The fit is written in cm³/s, so we multiply by $10^{-6}$ to get m³/s.

# %%
def dt_reactivity(T_keV):
    """Bosch-Hale D-T reactivity in m^3/s."""
    gamow_constant = 34.3827
    reduced_mass_c2_keV = 1124656
    c1, c2, c3, c4 = 1.17302e-9, 1.51361e-2, 7.51886e-3, 4.60643e-3
    c5, c6, c7 = 1.35000e-2, -1.06750e-4, 1.36600e-5
    theta = T_keV / (1 - T_keV * (c2 + T_keV * (c4 + T_keV * c6))
                     / (1 + T_keV * (c3 + T_keV * (c5 + T_keV * c7))))
    xi = (gamow_constant**2 / (4 * theta))**(1 / 3)
    return 1e-6 * c1 * theta * np.sqrt(xi / (reduced_mass_c2_keV * T_keV**3)) * np.exp(-3 * xi)


print(f"<sigma v> at 10 keV = {dt_reactivity(10.0):.3e} m^3/s")

# %% [markdown]
# ## Power balance on the grid
#
# Every grid point is an independent steady state. With uniform plasma,
#
# - pressure $p = 2 n T$ and stored energy $W = \tfrac{3}{2} p V$
# - fusion: $P_{fus} = n_D n_T \langle\sigma v\rangle V \times 17.6$ MeV;
#   only the 3.5 MeV alphas heat the plasma (neutrons leave)
# - Ohmic heating: Spitzer resistivity $\eta = 1.65\times10^{-9}\ln\Lambda / T^{3/2}$
#   with uniform current density $j = I/A$, so $P_{ohm} = \eta j^2 V$
# - bremsstrahlung: $P_{brem} = 5.35\times10^{-37} Z_{eff} n^2 \sqrt{T} V$
# - loss power: $W = \tau_E P_{loss}$, with IPB98(y,2)
#   $\tau_E = 0.0562\,H\,I^{0.93}B^{0.15}n_{19}^{0.41}P^{-0.69}R^{1.97}\epsilon^{0.58}\kappa^{0.78}M^{0.19}$.
#   Since $\tau_E$ depends on $P_{loss}$, solve for $P_{loss}$ directly:
#   $P_{loss} = (W / C)^{1/0.31}$, where $C$ is everything in $\tau_E$ except $P^{-0.69}$ (with $P$ in MW).
#
# Required auxiliary heating is what is left over:
#
# $$P_{aux} = P_{loss} - P_\alpha - P_{ohm}, \qquad Q = P_{fus} / P_{aux}$$
#
# $P_{loss}$ already includes radiation, so the power crossing the separatrix
# is $P_{sep} = P_{loss} - P_{brem}$.

# %%
T_grid_keV, n_grid_m3 = np.meshgrid(temperature_keV, density_m3)

pressure_Pa = 2 * n_grid_m3 * T_grid_keV * KEV_TO_J
thermal_energy_J = 1.5 * pressure_Pa * volume_m3

# Fusion
reaction_rate_per_s = (volume_m3 * deuterium_fraction * n_grid_m3
                       * (1 - deuterium_fraction) * n_grid_m3 * dt_reactivity(T_grid_keV))
alpha_W = reaction_rate_per_s * 3.5 * MEV_TO_J
neutron_W = reaction_rate_per_s * 14.1 * MEV_TO_J
fusion_W = alpha_W + neutron_W

# Ohmic heating
if ohmic_heating:
    resistivity_ohm_m = 1.65e-9 * coulomb_logarithm / T_grid_keV**1.5
    current_density_A_m2 = plasma_current_MA * 1e6 / cross_section_m2
    ohmic_W = resistivity_ohm_m * current_density_A_m2**2 * volume_m3
else:
    ohmic_W = np.zeros_like(T_grid_keV)

# Radiation
brem_W = 5.35e-37 * Z_EFF * n_grid_m3**2 * np.sqrt(T_grid_keV) * volume_m3

# IPB98(y,2) solved for the loss power
mean_ion_mass_amu = 2 * deuterium_fraction + 3 * (1 - deuterium_fraction)
confinement_factor = (0.0562 * H98 * plasma_current_MA**0.93 * toroidal_field_T**0.15
                      * (n_grid_m3 / 1e19)**0.41 * major_radius_m**1.97
                      * inverse_aspect_ratio**0.58 * elongation**0.78
                      * mean_ion_mass_amu**0.19)
loss_W = 1e6 * (thermal_energy_J / (1e6 * confinement_factor))**(1 / 0.31)
tau_E_s = thermal_energy_J / loss_W

separatrix_W = loss_W - brem_W
auxiliary_W = loss_W - alpha_W - ohmic_W

# Points where radiation exceeds the loss power make no sense in this model,
# so they are set to NaN and left blank on the plot.
valid = (separatrix_W >= 0) & (loss_W > 0)
fusion_W = np.where(valid, fusion_W, np.nan)
alpha_W = np.where(valid, alpha_W, np.nan)
loss_W = np.where(valid, loss_W, np.nan)
separatrix_W = np.where(valid, separatrix_W, np.nan)
auxiliary_W = np.where(valid, auxiliary_W, np.nan)

Q = np.full(T_grid_keV.shape, np.nan)
heated = valid & (auxiliary_W > 0)
Q[heated] = fusion_W[heated] / auxiliary_W[heated]

print(f"Valid grid points: {np.count_nonzero(valid)} / {valid.size}")

# %% [markdown]
# ## Operating limits
#
# These are drawn as lines on the plot, not used to hide points.
#
# - Greenwald density: $n_G = 10^{20}\, I / (\pi a^2)$ [m⁻³, I in MA]
# - normalized beta: $\beta_T = 2\mu_0 p / B^2$, $\beta_N = 100\,\beta_T\, a B / I$
# - L–H threshold (Martin 2008): $P_{LH} = 0.0488\, n_{20}^{0.717} B^{0.803} S^{0.941}$ MW.
#   Points with $P_{loss} < P_{LH}$ would not be in H-mode, so using the H-mode
#   scaling there is an extrapolation.

# %%
greenwald_density_m3 = 1e20 * plasma_current_MA / (np.pi * minor_radius_m**2)
greenwald_fraction = n_grid_m3 / greenwald_density_m3

beta_T = 2 * MU0 * pressure_Pa / toroidal_field_T**2
beta_N = 100 * beta_T * minor_radius_m * toroidal_field_T / plasma_current_MA

lh_threshold_W = (1e6 * 0.0488 * (n_grid_m3 / 1e20)**0.717
                  * toroidal_field_T**0.803 * surface_m2**0.941)

greenwald_fraction = np.where(valid, greenwald_fraction, np.nan)
beta_N = np.where(valid, beta_N, np.nan)

heating_surplus = valid & (auxiliary_W < 0)        # alpha + ohmic already more than enough
below_lh = valid & (loss_W < lh_threshold_W)

# %% [markdown]
# ## Check one point
#
# Power budget at the grid point nearest $n_e = 10^{20}$ m⁻³ and $T = 10$ keV. In steady state,
# heating in ($P_{aux} + P_\alpha + P_{ohm}$) should equal losses out ($P_{sep} + P_{brem}$).

# %%
i_n = np.argmin(np.abs(density_m3 - 1e20))
i_T = np.argmin(np.abs(temperature_keV - 10.0))
print(f"n_e = {density_m3[i_n]:.3e} m^-3, T = {temperature_keV[i_T]:g} keV")
print(f"  P_fusion  = {fusion_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_alpha   = {alpha_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_ohmic   = {ohmic_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_brem    = {brem_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_loss    = {loss_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_sep     = {separatrix_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  P_aux     = {auxiliary_W[i_n, i_T] / 1e6:9.3f} MW")
print(f"  tau_E     = {tau_E_s[i_n, i_T]:9.4f} s")
print(f"  Q         = {Q[i_n, i_T]:9.3f}")

heating_in = auxiliary_W + alpha_W + ohmic_W
losses_out = separatrix_W + brem_W
imbalance = np.abs(heating_in[valid] - losses_out[valid]) / loss_W[valid]
print(f"Largest relative heating/loss imbalance on the grid: {imbalance.max():.1e}")

# %% [markdown]
# ## POPCON plot
#
# - red solid: fusion power [MW], heavy line = 500 MW boundary
# - blue dashed: required auxiliary heating [MW], heavy lines = 0 and 120 MW
# - purple dotted: fusion gain $Q$ (undefined where $P_{aux} \le 0$)
# - green / pink: Greenwald and $\beta_N$ limits; density and beta grow upward
# - orange shading: alpha + Ohmic heating is already more than the losses
# - yellow hatching: below the L–H threshold, so H-mode confinement is an extrapolation
# - gray: invalid (radiation larger than the loss power)

# %%
density_20 = density_m3 / 1e20


def draw_contours(ax, values, levels, color, style, width):
    """Draw only the levels that actually cross the data, so contour() does not warn."""
    finite = np.isfinite(values)
    levels_inside = []
    for level in levels:
        if values[finite].min() < level < values[finite].max():
            levels_inside.append(level)
    if not levels_inside:
        return None
    return ax.contour(temperature_keV, density_20, np.ma.masked_invalid(values),
                      levels=levels_inside, colors=[color], linestyles=style, linewidths=width)


fig, ax = plt.subplots(figsize=(13, 8))
fig.subplots_adjust(right=0.70)

# Shaded regions
region_handles = []
regions = [
    (~valid, "#b9b9b9", None, "Invalid (P_brem > P_loss)"),
    (heating_surplus, "#f3bd85", None, "Heating surplus (P_aux < 0)"),
    (below_lh, "#fff0a3", "//", "Below L–H threshold"),
]
for region, color, hatch, label in regions:
    if np.any(region):
        ax.contourf(temperature_keV, density_20, region.astype(float),
                    levels=[0.5, 1.5], colors=[color], hatches=[hatch], alpha=0.35)
        region_handles.append(Patch(facecolor=color, hatch=hatch, alpha=0.5, label=label))

# Labelled contour families
line_handles = []
families = [
    (fusion_W / 1e6, fusion_levels_MW, "#c24035", "solid", "Fusion power [MW]"),
    (auxiliary_W / 1e6, auxiliary_levels_MW, "#2166a5", "dashed", "Auxiliary heating [MW]"),
    (Q, Q_levels, "#7853a4", "dotted", "Fusion gain Q"),
]
for values, levels, color, style, label in families:
    contours = draw_contours(ax, values, levels, color, style, 1.1)
    if contours is not None:
        ax.clabel(contours, fmt="%g", fontsize=9)
        line_handles.append(Line2D([], [], color=color, linestyle=style, label=label))

# Heavy boundary lines
zero_label = "Zero auxiliary heating" if ohmic_heating else "Alpha-only ignition"
boundaries = [
    (auxiliary_W / 1e6, 0, "#222222", "solid", zero_label),
    (auxiliary_W / 1e6, auxiliary_ceiling_MW, "#2166a5", "dashed",
     f"Auxiliary ceiling: {auxiliary_ceiling_MW:g} MW"),
    (fusion_W / 1e6, fusion_boundary_MW, "#c24035", "solid",
     f"Fusion boundary: {fusion_boundary_MW:g} MW"),
    (greenwald_fraction, greenwald_fraction_limit, "#168344", "dashdot",
     f"Greenwald fraction: {greenwald_fraction_limit:g}"),
    (beta_N, beta_N_limit, "#b63480", "dashdot", f"Normalized beta: {beta_N_limit:g}"),
    ((loss_W - lh_threshold_W) / 1e6, 0, "#b58013", "dotted", "L–H threshold (Martin)"),
]
for values, level, color, style, label in boundaries:
    if draw_contours(ax, values, [level], color, style, 2.1) is not None:
        line_handles.append(Line2D([], [], color=color, linestyle=style, linewidth=2.1, label=label))

ax.set(xlabel="Temperature T_e = T_i [keV]", ylabel=r"Electron density [$10^{20}$ m$^{-3}$]")
ax.set_title(f"Uniform D–T POPCON:  R = {major_radius_m:g} m, a = {minor_radius_m:g} m, "
             f"κ = {elongation:g}, B = {toroidal_field_T:g} T, I = {plasma_current_MA:g} MA, "
             f"H98 = {H98:g}")
ax.grid(alpha=0.15)
ax.legend(handles=line_handles + region_handles, loc="upper left",
          bbox_to_anchor=(1.02, 1), frameon=False, fontsize=10, labelspacing=1.1)
plt.show()
