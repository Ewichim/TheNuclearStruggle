# Compare the Part 2 results of the toroidal 3D DAGMC model (part_2.py) with
# the parameterized slab model (part_2_slab.py).
#
# This script reads saved CSV tables from one run folder of each model.
# It saves the plots in a new outputs/comparison_<UTC time>/:
#
#   *_side_by_side.png  toroidal on the left, slab on the right, same axes
#   *_comparison.png    both geometries on common axes (or matched panels)
#   Part C uses the two comparison plots for total and component heating.
#
# Run with:  conda activate ZClass;  python compare_part_2.py

import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")       # save figures without opening windows
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

# %% Settings
# None picks the newest complete run of each model in outputs/; give a folder name to pin one.
toroidal_run_name = None          # e.g. "part2_20261203T230449851263Z"
slab_run_name = None              # e.g. "part2_slab_20261203T230458265847Z"

natural_li6_percent = 7.59        # natural Li-6 atom percent (OpenMC's natural abundance, as in the notebooks)
radial_limits_cm = (150, 520)     # radial window for the D5/D6 plots; slab bins inside 150 cm must be empty

STUDY_DIRECTORY = Path(__file__).resolve().parent
OUTPUTS_DIRECTORY = STUDY_DIRECTORY / "outputs"

# Files a run folder must have to count as complete
toroidal_files = ["A_results.csv", "B_results.csv", "C_results.csv", "D_results.csv", "D_tbr_rz.csv",
                  "A_vessel_helium.png", "B_first_wall_dpa.png", "C_tf_heating.png",
                  "C_tf_heating_components.png", "D_tbr.png", "D_tbr_rz_maps.png", "D_tbr_midplane.png",
                  "run_settings.json"]
slab_files = ["A_results.csv", "B_results.csv", "C_results.csv", "D_results.csv", "D_tbr_xz.csv",
              "A_vessel_helium.png", "B_first_wall_dpa.png", "C_tf_heating.png",
              "C_tf_heating_components.png", "D_tbr.png", "D_tbr_xz_maps.png", "D_tbr_midplane.png",
              "run_settings.json"]

# Plot styling: the notebooks' colours for liquids and greys for the two geometries
liquid_colors = {"FLiBe": "#257de0", "Pb–17Li": "#f47230"}
steel_color = "#666666"
geometry_colors = {"toroidal": "#333333", "slab": "#aaaaaa"}
geometry_markers = {"toroidal": "o", "slab": "s"}
geometry_lines = {"toroidal": "-", "slab": "--"}
error_style = {"elinewidth": 1, "capsize": 3}


# %% Helper functions
def newest_complete_run(is_this_model, required_files):
    """Newest run folder (names end in a UTC timestamp) that has every required file."""
    candidates = []
    for folder in OUTPUTS_DIRECTORY.iterdir():
        if folder.is_dir() and is_this_model(folder.name):
            candidates.append(folder)
    for folder in sorted(candidates, reverse=True):
        complete = True
        for name in required_files:
            if not (folder / name).is_file():
                complete = False
        if complete:
            return folder.name
    raise RuntimeError("No complete run folder found in outputs/.")


def read_results(path):
    """Read a results CSV into {(case, quantity): (value, std_dev, unit)}."""
    results = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["std_dev"] == "":
                continue            # B's difference row is a summary with no std_dev; plots use the cases
            results[(row["case"], row["quantity"])] = (float(row["value"]), float(row["std_dev"]), row["unit"])
    return results


def read_tbr_maps(path, radial_low_column, radial_high_column):
    """Read a D mesh CSV into radial edges, z edges, and {case: array of shape (z bins, radial bins)}."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    radial_values = []
    z_values = []
    for row in rows:
        radial_values += [float(row[radial_low_column]), float(row[radial_high_column])]
        z_values += [float(row["z_low_cm"]), float(row["z_high_cm"])]
    radial_edges = np.unique(radial_values)
    z_edges = np.unique(z_values)
    maps = {}
    for row in rows:
        if row["case"] not in maps:
            maps[row["case"]] = np.zeros((len(z_edges) - 1, len(radial_edges) - 1))
        i_radial = np.searchsorted(radial_edges, float(row[radial_low_column]))
        i_z = np.searchsorted(z_edges, float(row["z_low_cm"]))
        maps[row["case"]][i_z, i_radial] = float(row["tbr_contribution"])
    return radial_edges, z_edges, maps


def fold_slab_halves(x_edges, tbr_map):
    """Add the -x and +x bins at the same |x| (both mirror halves of the slab)."""
    i_x_zero = int(np.argmin(np.abs(x_edges)))
    if x_edges[i_x_zero] != 0.0 or not np.array_equal(-x_edges[::-1], x_edges):
        raise RuntimeError("The slab x bins are not mirror images about x = 0.")
    right_half = tbr_map[:, i_x_zero:]                  # x = 0 outwards
    left_half = tbr_map[:, :i_x_zero][:, ::-1]          # x = 0 outwards on the -x side
    return x_edges[i_x_zero:], right_half + left_half


def midplane_profile(z_edges, tbr_map):
    """Sum the two rows next to z = 0 (z = -20 to 0 cm and 0 to +20 cm)."""
    i_z_zero = int(np.argmin(np.abs(z_edges)))
    if z_edges[i_z_zero] != 0.0:
        raise RuntimeError("z = 0 is not a mesh edge.")
    return tbr_map[i_z_zero - 1] + tbr_map[i_z_zero], z_edges[i_z_zero - 1], z_edges[i_z_zero + 1]


# %% Choose the two runs and make the output folder
if toroidal_run_name is None:
    toroidal_run_name = newest_complete_run(
        lambda name: name.startswith("part2_") and not name.startswith("part2_slab_"), toroidal_files)
if slab_run_name is None:
    slab_run_name = newest_complete_run(lambda name: name.startswith("part2_slab_"), slab_files)
run_folders = {"toroidal": OUTPUTS_DIRECTORY / toroidal_run_name, "slab": OUTPUTS_DIRECTORY / slab_run_name}
geometries = ["toroidal", "slab"]

settings = {}
for geometry in geometries:
    settings[geometry] = json.loads((run_folders[geometry] / "run_settings.json").read_text())
if settings["toroidal"]["enriched_li6_percent"] != settings["slab"]["enriched_li6_percent"]:
    raise RuntimeError("The two runs use different Li-6 enrichments; their D cases do not match.")
enriched_li6_percent = settings["toroidal"]["enriched_li6_percent"]

geometry_names = {"toroidal": "Toroidal 3D DAGMC", "slab": "Parameterized slab"}
geometry_labels = {}
for geometry in geometries:
    geometry_labels[geometry] = f"{geometry_names[geometry]} ({settings[geometry]['result_label']})"
    print(f"{geometry:>8}: outputs/{run_folders[geometry].name} — {settings[geometry]['result_label']}")

comparison_directory = OUTPUTS_DIRECTORY / ("comparison_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
comparison_directory.mkdir(parents=True)
shutil.copy2(STUDY_DIRECTORY / "compare_part_2.py", comparison_directory / "compare_part_2.py")
with (comparison_directory / "compared_runs.json").open("w") as stream:
    json.dump({"toroidal_run": toroidal_run_name, "slab_run": slab_run_name,
               "toroidal_histories": settings["toroidal"]["result_label"],
               "slab_histories": settings["slab"]["result_label"]}, stream, indent=2)


# %% Read the saved results and match them by case and quantity
results = {}
for geometry in geometries:
    results[geometry] = {}
    for section in ["A", "B", "C", "D"]:
        results[geometry].update(read_results(run_folders[geometry] / f"{section}_results.csv"))

enriched_name = f"li{enriched_li6_percent:g}"
cases_D = ["D_flibe_natural", f"D_flibe_{enriched_name}", "D_pbli_natural", f"D_pbli_{enriched_name}"]
liquid_of_case = {"D_flibe_natural": "FLiBe", f"D_flibe_{enriched_name}": "FLiBe",
                  "D_pbli_natural": "Pb–17Li", f"D_pbli_{enriched_name}": "Pb–17Li"}
li6_of_case = {"D_flibe_natural": natural_li6_percent, f"D_flibe_{enriched_name}": enriched_li6_percent,
               "D_pbli_natural": natural_li6_percent, f"D_pbli_{enriched_name}": enriched_li6_percent}
case_labels = {"D_flibe_natural": f"FLiBe, natural Li ({natural_li6_percent:g}% Li-6)",
               f"D_flibe_{enriched_name}": f"FLiBe, enriched Li ({enriched_li6_percent:g}% Li-6)",
               "D_pbli_natural": f"Pb–17Li, natural Li ({natural_li6_percent:g}% Li-6)",
               f"D_pbli_{enriched_name}": f"Pb–17Li, enriched Li ({enriched_li6_percent:g}% Li-6)"}

helium_quantities = ["He-4", "He-3", "total"]
cases_B = ["B_pbli_natural", "B_flibe_natural"]
blanket_names_B = {"B_pbli_natural": "Pb–17Li", "B_flibe_natural": "FLiBe"}
cases_C = ["C_tf_ss316", "C_tf_ss316_cu"]
tf_labels = {"C_tf_ss316": "TF 100% SS316", "C_tf_ss316_cu": "TF 50% SS316 + 50% Cu"}

# Every quantity that is plotted, with both geometries side by side (also saved as a table)
compared = []
for isotope in helium_quantities:
    compared.append(("A_flibe_natural", f"vessel helium {isotope}"))
for case_name in cases_B:
    compared.append((case_name, "first wall dpa"))
for case_name in cases_C:
    for part in ["total", "neutron", "photon-related"]:
        compared.append((case_name, f"TF heating {part}"))
for case_name in cases_D:
    compared.append((case_name, "TBR"))

with (comparison_directory / "matched_results.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(["case", "quantity", "unit", "toroidal_value", "toroidal_std_dev", "slab_value",
                     "slab_std_dev", "slab_over_toroidal"])
    for key in compared:
        toroidal_value, toroidal_sigma, toroidal_unit = results["toroidal"][key]
        slab_value, slab_sigma, slab_unit = results["slab"][key]
        if toroidal_unit != slab_unit:
            raise RuntimeError(f"{key}: units differ ({toroidal_unit} vs {slab_unit}).")
        writer.writerow([key[0], key[1], toroidal_unit, toroidal_value, toroidal_sigma, slab_value, slab_sigma,
                         slab_value / toroidal_value])
        print(f"   {key[0]:>16} {key[1]:<26}: toroidal {toroidal_value:.4g} ± {toroidal_sigma:.2g}, "
              f"slab {slab_value:.4g} ± {slab_sigma:.2g} {toroidal_unit}")

# TF heating in MW (the CSVs store W)
heating_MW = {}
for geometry in geometries:
    for case_name in cases_C:
        for part in ["total", "neutron", "photon-related"]:
            value, sigma, unit = results[geometry][(case_name, f"TF heating {part}")]
            if unit != "W":
                raise RuntimeError(f"{case_name} {part}: expected W, found {unit}.")
            heating_MW[(geometry, case_name, part)] = (value / 1e6, sigma / 1e6)

# D mesh maps. Toroidal: R-z rings. Slab: x-z bins, folded onto |x| by adding the two mirror halves.
r_edges_cm, z_edges_toroidal_cm, maps_toroidal = read_tbr_maps(run_folders["toroidal"] / "D_tbr_rz.csv",
                                                                "r_low_cm", "r_high_cm")
x_edges_cm, z_edges_slab_cm, maps_slab_xz = read_tbr_maps(run_folders["slab"] / "D_tbr_xz.csv",
                                                          "x_low_cm", "x_high_cm")
radial_edges = {"toroidal": r_edges_cm}
z_edges = {"toroidal": z_edges_toroidal_cm, "slab": z_edges_slab_cm}
tbr_maps = {"toroidal": maps_toroidal, "slab": {}}
for case_name in cases_D:
    abs_x_edges_cm, tbr_maps["slab"][case_name] = fold_slab_halves(x_edges_cm, maps_slab_xz[case_name])
radial_edges["slab"] = abs_x_edges_cm

# Check: the bins read back from each CSV add up to that run's whole-blanket TBR
for geometry in geometries:
    for case_name in cases_D:
        tbr = results[geometry][(case_name, "TBR")][0]
        bin_sum = tbr_maps[geometry][case_name].sum()
        if abs(bin_sum - tbr) / tbr > 1e-9:
            raise RuntimeError(f"{geometry} {case_name}: mesh bins add up to {bin_sum}, not the TBR {tbr}.")
    print(f"{geometry:>8}: D mesh bins add up to the TBR for all four cases")

# The D5/D6 plots start at radial_limits_cm[0]; the slab must have nothing inside it (bore and CS region)
abs_x_centers_cm = (abs_x_edges_cm[:-1] + abs_x_edges_cm[1:]) / 2
for case_name in cases_D:
    if tbr_maps["slab"][case_name][:, abs_x_centers_cm < radial_limits_cm[0]].any():
        raise RuntimeError(f"slab {case_name}: tritium is bred inside |x| = {radial_limits_cm[0]} cm; "
                           "lower radial_limits_cm.")


# %% A4: vessel helium
figure, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for axis, geometry in zip(axes, geometries):
    for position, isotope in enumerate(helium_quantities):
        value, sigma, unit = results[geometry][("A_flibe_natural", f"vessel helium {isotope}")]
        axis.errorbar(position, value, yerr=sigma, fmt="o", color=steel_color, markersize=5, **error_style)
        axis.annotate(f"{value:.3g}", (position, value), xytext=(8, 0), textcoords="offset points",
                      va="center", fontsize=8)
    axis.set_xticks(range(len(helium_quantities)), helium_quantities)
    axis.set_xlim(-0.5, len(helium_quantities) - 0.3)
    axis.set_yscale("log")
    axis.set_title(geometry_labels[geometry], fontsize=10)
    axis.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("Helium [appm per full-power year]")
figure.suptitle("A: helium in the SS316 vacuum vessel, 200 MW (±1σ)")
figure.savefig(comparison_directory / "A_vessel_helium_side_by_side.png", dpi=150, bbox_inches="tight")
plt.close(figure)

figure, axis = plt.subplots(figsize=(6.5, 4.2))
for geometry, offset in (("toroidal", -0.1), ("slab", 0.1)):
    values = []
    sigmas = []
    for isotope in helium_quantities:
        value, sigma, unit = results[geometry][("A_flibe_natural", f"vessel helium {isotope}")]
        values.append(value)
        sigmas.append(sigma)
    axis.errorbar(np.arange(len(helium_quantities)) + offset, values, yerr=sigmas, fmt=geometry_markers[geometry],
                  color=geometry_colors[geometry], markersize=5, label=geometry_labels[geometry], **error_style)
axis.set_xticks(range(len(helium_quantities)), helium_quantities)
axis.set_xlim(-0.5, len(helium_quantities) - 0.5)
axis.set_yscale("log")
axis.set(ylabel="Helium [appm per full-power year]", title="A: vessel helium, toroidal vs slab (±1σ)")
axis.legend(fontsize=8, loc="center right")
axis.grid(axis="y", alpha=0.3)
figure.savefig(comparison_directory / "A_vessel_helium_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% B4: first-wall damage
largest_dpa = 0.0
for geometry in geometries:
    for case_name in cases_B:
        largest_dpa = max(largest_dpa, results[geometry][(case_name, "first wall dpa")][0])

figure, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for axis, geometry in zip(axes, geometries):
    for position, case_name in enumerate(cases_B):
        value, sigma, unit = results[geometry][(case_name, "first wall dpa")]
        bars = axis.bar(position, value, width=0.55, color=liquid_colors[blanket_names_B[case_name]],
                        yerr=sigma, error_kw=error_style)
        axis.bar_label(bars, fmt="%.3f", fontsize=8, padding=2)
    axis.set_xticks(range(len(cases_B)), [blanket_names_B[case_name] for case_name in cases_B])
    axis.set_ylim(0, 1.15 * largest_dpa)
    axis.set_title(geometry_labels[geometry], fontsize=10)
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
axes[0].set_ylabel("Wall-average damage [dpa per full-power year]")
figure.suptitle("B: tungsten first-wall damage by blanket liquid, 200 MW (±1σ)")
figure.savefig(comparison_directory / "B_first_wall_dpa_side_by_side.png", dpi=150, bbox_inches="tight")
plt.close(figure)

figure, axis = plt.subplots(figsize=(6.5, 4.2))
for geometry, offset in (("toroidal", -0.15), ("slab", 0.15)):
    values = []
    sigmas = []
    for case_name in cases_B:
        value, sigma, unit = results[geometry][(case_name, "first wall dpa")]
        values.append(value)
        sigmas.append(sigma)
    bars = axis.bar(np.arange(len(cases_B)) + offset, values, width=0.3, color=geometry_colors[geometry],
                    yerr=sigmas, error_kw=error_style, label=geometry_labels[geometry])
    axis.bar_label(bars, fmt="%.3f", fontsize=8, padding=2)
axis.set_xticks(range(len(cases_B)), [f"{blanket_names_B[case_name]} blanket" for case_name in cases_B])
axis.set_ylim(0, 1.3 * largest_dpa)
axis.set(ylabel="Wall-average damage [dpa per full-power year]",
         title="B: first-wall damage, toroidal vs slab (±1σ)")
axis.legend(fontsize=8, loc="upper right")
axis.grid(axis="y", alpha=0.3)
axis.set_axisbelow(True)
figure.savefig(comparison_directory / "B_first_wall_dpa_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% C4: total TF heating
largest_total_MW = 0.0
for geometry in geometries:
    for case_name in cases_C:
        largest_total_MW = max(largest_total_MW, heating_MW[(geometry, case_name, "total")][0])

figure, axis = plt.subplots(figsize=(6.5, 4.2))
for geometry, offset in (("toroidal", -0.15), ("slab", 0.15)):
    values = []
    sigmas = []
    for case_name in cases_C:
        values.append(heating_MW[(geometry, case_name, "total")][0])
        sigmas.append(heating_MW[(geometry, case_name, "total")][1])
    bars = axis.bar(np.arange(len(cases_C)) + offset, values, width=0.3, color=geometry_colors[geometry],
                    yerr=sigmas, error_kw=error_style, label=geometry_labels[geometry])
    axis.bar_label(bars, fmt="%.2f", fontsize=8, padding=2)
axis.set_xticks(range(len(cases_C)), [tf_labels[case_name] for case_name in cases_C])
axis.set_ylim(0, 1.3 * largest_total_MW)
axis.set(ylabel="Prompt TF heating, total [MW]", title="C: total TF heating, toroidal vs slab (±1σ)")
axis.legend(fontsize=8, loc="upper left")
axis.grid(axis="y", alpha=0.3)
axis.set_axisbelow(True)
figure.savefig(comparison_directory / "C_tf_heating_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% C5: neutron and photon-related TF heating
heating_parts = ["neutron", "photon-related"]
heating_part_names = {"neutron": "Neutron", "photon-related": "Photon-related"}

# One panel per heating part (their sizes differ by about 20×), linear axes from zero
figure, axes = plt.subplots(1, 2, figsize=(10, 4.2))
for axis, part in zip(axes, heating_parts):
    largest_part_MW = 0.0
    for geometry, offset in (("toroidal", -0.15), ("slab", 0.15)):
        values = []
        sigmas = []
        for case_name in cases_C:
            values.append(heating_MW[(geometry, case_name, part)][0])
            sigmas.append(heating_MW[(geometry, case_name, part)][1])
            largest_part_MW = max(largest_part_MW, heating_MW[(geometry, case_name, part)][0])
        bars = axis.bar(np.arange(len(cases_C)) + offset, values, width=0.3, color=geometry_colors[geometry],
                        yerr=sigmas, error_kw=error_style, label=geometry_labels[geometry])
        axis.bar_label(bars, fmt="%#.3g", fontsize=8, padding=2)
    axis.set_xticks(range(len(cases_C)), [tf_labels[case_name] for case_name in cases_C], fontsize=9)
    axis.set_ylim(0, 1.3 * largest_part_MW)
    axis.set(ylabel=f"{heating_part_names[part]} TF heating [MW]", title=f"{heating_part_names[part]} heating")
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
axes[0].legend(fontsize=8, loc="upper left")
figure.suptitle("C: TF heating parts, toroidal vs slab (±1σ; photon-related = photon bin)")
figure.savefig(comparison_directory / "C_tf_heating_components_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% D4: whole-blanket TBR against the Li-6 fraction
liquid_cases = {"FLiBe": cases_D[:2], "Pb–17Li": cases_D[2:]}
liquid_markers = {"FLiBe": "o", "Pb–17Li": "s"}

figure, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
for axis, geometry in zip(axes, geometries):
    for liquid, case_pair in liquid_cases.items():
        li6 = []
        values = []
        sigmas = []
        for case_name in case_pair:
            li6.append(li6_of_case[case_name])
            values.append(results[geometry][(case_name, "TBR")][0])
            sigmas.append(results[geometry][(case_name, "TBR")][1])
        axis.errorbar(li6, values, yerr=sigmas, fmt=liquid_markers[liquid] + "-", color=liquid_colors[liquid],
                      markersize=5, label=liquid, **error_style)
    axis.axhline(1.0, color="0.4", linestyle=":", linewidth=1, label="TBR = 1")
    axis.set(xlim=(0, 40), ylim=(0.5, 1.4), xlabel="Li-6 atoms / all Li atoms [%]")
    axis.set_title(geometry_labels[geometry], fontsize=10)
    axis.grid(alpha=0.3)
axes[0].set_ylabel("TBR (±1σ)")
axes[0].legend(fontsize=8, loc="lower right")
figure.suptitle("D: whole-blanket tritium breeding ratio")
figure.savefig(comparison_directory / "D_tbr_side_by_side.png", dpi=150, bbox_inches="tight")
plt.close(figure)

figure, axis = plt.subplots(figsize=(7, 4.5))
for geometry in geometries:
    for liquid, case_pair in liquid_cases.items():
        li6 = []
        values = []
        sigmas = []
        for case_name in case_pair:
            li6.append(li6_of_case[case_name])
            values.append(results[geometry][(case_name, "TBR")][0])
            sigmas.append(results[geometry][(case_name, "TBR")][1])
        axis.errorbar(li6, values, yerr=sigmas, fmt=geometry_markers[geometry], linestyle=geometry_lines[geometry],
                      color=liquid_colors[liquid], markersize=5, label=f"{liquid}, {geometry_names[geometry]}",
                      **error_style)
axis.axhline(1.0, color="0.4", linestyle=":", linewidth=1, label="TBR = 1")
axis.set(xlim=(0, 40), ylim=(0.5, 1.4), xlabel="Li-6 atoms / all Li atoms [%]", ylabel="TBR (±1σ)",
         title="D: TBR, toroidal (solid) vs slab (dashed)")
axis.legend(fontsize=8, loc="lower right")
axis.grid(alpha=0.3)
figure.savefig(comparison_directory / "D_tbr_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% D5: tritium maps
# Use the same colour scale for both map figures.
largest_bin = 0.0
for geometry in geometries:
    for case_name in cases_D:
        largest_bin = max(largest_bin, tbr_maps[geometry][case_name].max())
colour_scale = LogNorm(vmin=largest_bin * 1e-4, vmax=largest_bin)

# Show the actual +x slab bins here. The matched maps below use the sum of both halves.
i_x_zero = np.searchsorted(x_edges_cm, 0.0)
figure, axes = plt.subplots(2, 4, figsize=(11, 7.5), sharex=True, sharey=True, layout="constrained")
for geometry_index, geometry in enumerate(geometries):
    for row, (liquid, case_pair) in enumerate(liquid_cases.items()):
        for pair_index, case_name in enumerate(case_pair):
            axis = axes[row, 2 * geometry_index + pair_index]
            values = maps_toroidal[case_name] if geometry == "toroidal" else maps_slab_xz[case_name][:, i_x_zero:]
            image = axis.pcolormesh(radial_edges[geometry], z_edges[geometry], np.ma.masked_less_equal(values, 0),
                                    cmap="viridis", norm=colour_scale)
            axis.set(aspect="equal", xlim=radial_limits_cm, ylim=(-300, 300))
            axis.set_xticks([200, 300, 400, 500])
            axis.tick_params(labelsize=8)
            if row == 0:
                model = "Toroidal" if geometry == "toroidal" else "Slab (+x)"
                axis.set_title(f"{model}\n{li6_of_case[case_name]:g}% Li-6", fontsize=10)
            else:
                axis.set_xlabel("R [cm]" if geometry == "toroidal" else "x [cm]")
            if axis is axes[row, 0]:
                axis.set_ylabel(f"{liquid}\nz [cm]")
figure.colorbar(image, ax=axes, shrink=0.7, label="TBR contribution per bin")
figure.suptitle("Tritium breeding by location\nToroidal rings and one slab half, 10 × 20 cm bins", fontsize=13)
figure.savefig(comparison_directory / "D_tbr_maps_side_by_side.png", dpi=150, bbox_inches="tight")
plt.close(figure)

# Comparison: matched cases in pairs (toroidal, slab with both halves added)
panel_titles = {"toroidal": "Toroidal: R–z rings (360°)", "slab": "Slab: |x|–z, ±x halves added"}
radial_axis_labels = {"toroidal": "Major radius R [cm]", "slab": "Slab radius |x| [cm]"}

figure, axes = plt.subplots(2, 4, figsize=(13, 10), sharey=True, layout="constrained")
for row, case_pair in enumerate(liquid_cases.values()):
    for pair_index, case_name in enumerate(case_pair):
        for geometry_index, geometry in enumerate(geometries):
            axis = axes[row, 2 * pair_index + geometry_index]
            shown = np.ma.masked_where(tbr_maps[geometry][case_name] <= 0, tbr_maps[geometry][case_name])
            image = axis.pcolormesh(radial_edges[geometry], z_edges[geometry], shown, cmap="viridis",
                                    norm=colour_scale)
            tbr, sigma, unit = results[geometry][(case_name, "TBR")]
            axis.set_title(f"{case_labels[case_name]}\n{panel_titles[geometry]}\nTBR = {tbr:.3f} ± {sigma:.3f}",
                           fontsize=8)
            axis.set(aspect="equal", xlim=radial_limits_cm, ylim=(-300, 300))
            if row == 1:          # same geometry in each column, so label the bottom row only
                axis.set_xlabel(radial_axis_labels[geometry], fontsize=8)
            axis.tick_params(labelsize=8)
for axis in axes[:, 0]:
    axis.set_ylabel("z [cm]")
figure.colorbar(image, ax=axes, shrink=0.6, label="TBR contribution per bin")
figure.suptitle("D: where tritium is bred, toroidal vs slab (shared log colour scale, four decades)")
figure.text(0.01, -0.01,
            "Each bin is 10 cm radially × 20 cm in z, and the bins of each panel add up to its TBR. "
            "Toroidal bins are rings swept 360° around the machine axis (R = major radius).\n"
            "Slab bins run through the full extrusion depth in y; the −x and +x bins at the same |x| are "
            "added, so each slab panel holds both mirror halves. Blank bins have no score.",
            fontsize=8, va="top")
figure.savefig(comparison_directory / "D_tbr_maps_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% D6: midplane tritium profiles (z = -20 to +20 cm)
radial_centers = {}
profiles = {}
for geometry in geometries:
    radial_centers[geometry] = (radial_edges[geometry][:-1] + radial_edges[geometry][1:]) / 2
    for case_name in cases_D:
        profile, band_low_cm, band_high_cm = midplane_profile(z_edges[geometry], tbr_maps[geometry][case_name])
        profiles[(geometry, case_name)] = profile
largest_profile = 0.0
for profile in profiles.values():
    largest_profile = max(largest_profile, profile.max())
band_text = f"z = −{abs(band_low_cm):g} to +{band_high_cm:g} cm"

figure, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
for axis, geometry in zip(axes, geometries):
    for case_name in cases_D:
        linestyle = "-" if case_name.endswith("natural") else "--"
        axis.plot(radial_centers[geometry], profiles[(geometry, case_name)], linestyle, marker=".", markersize=4,
                  color=liquid_colors[liquid_of_case[case_name]], label=case_labels[case_name])
    axis.set(xlim=radial_limits_cm, ylim=(0, 1.08 * largest_profile), xlabel=radial_axis_labels[geometry])
    axis.set_title(geometry_labels[geometry], fontsize=10)
    axis.grid(alpha=0.3)
axes[0].set_ylabel("TBR contribution per 10 cm radial bin")
axes[0].legend(fontsize=8, loc="upper center")
figure.suptitle(f"D: midplane tritium breeding, {band_text} (slab: both mirror halves added)")
figure.savefig(comparison_directory / "D_tbr_midplane_side_by_side.png", dpi=150, bbox_inches="tight")
plt.close(figure)

figure, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
for axis, case_name in zip(axes.ravel(), cases_D):
    for geometry in geometries:
        axis.plot(radial_centers[geometry], profiles[(geometry, case_name)], geometry_lines[geometry],
                  marker=geometry_markers[geometry], markersize=3, color=liquid_colors[liquid_of_case[case_name]],
                  label=geometry_labels[geometry])
    axis.set_title(case_labels[case_name], fontsize=10)
    axis.set(xlim=radial_limits_cm, ylim=(0, 1.08 * largest_profile))
    axis.grid(alpha=0.3)
for axis in axes[1]:
    axis.set_xlabel("Toroidal: R  |  Slab: |x|  [cm]")
for axis in axes[:, 0]:
    axis.set_ylabel("TBR contribution per\n10 cm radial bin")
axes[0, 0].legend(fontsize=7, loc="upper center")
figure.suptitle(f"D: midplane tritium breeding, toroidal (solid) vs slab (dashed), {band_text}\n"
                "Slab: −x and +x bins at the same |x| added (both mirror halves). No error bars: "
                "the covariance of the summed bins is not saved.", fontsize=10)
figure.savefig(comparison_directory / "D_tbr_midplane_comparison.png", dpi=150, bbox_inches="tight")
plt.close(figure)


# %% Output files
print(f"Comparison folder: {comparison_directory}")
for path in sorted(comparison_directory.iterdir()):
    print(f"   {path.name}")
