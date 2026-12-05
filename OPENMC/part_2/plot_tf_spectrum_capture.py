# ---
# jupyter:
#   kernelspec:
#     display_name: Python (ZClass)
#     language: python
#     name: zclass
# ---

# %% [markdown]
# # TF-entry neutron spectrum and radiative capture
#
# This plot reads a saved Part C spectrum. The tally counts neutron crossings
# into the TF coils, including repeat entries. The left axis shows entries per
# source neutron per decade of energy. The right axis shows the microscopic
# $(n,\gamma)$ cross section for natural copper and the modeled SS316 alloy.
# Both curves use the same incident neutron energy as the entry spectrum.

# %%
import csv
from datetime import datetime, timezone
from pathlib import Path
import sys

import matplotlib
in_notebook = "ipykernel" in sys.modules
if not in_notebook:
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openmc
from openmc.plotter import calculate_cexs

spectrum_run_name = None  # None finds the newest saved spectrum in outputs/.
spectrum_case = None      # None uses the first case. Example: "Slab, SS316".
energy_limits_eV = None    # None shows the full spectrum. Use (1e3, 1e5) to zoom in.

try:
    study_directory = Path(__file__).resolve().parent
except NameError:
    study_directory = Path.cwd()
    if (study_directory / "OPENMC" / "part_2").is_dir():
        study_directory = study_directory / "OPENMC" / "part_2"
    elif (study_directory / "part_2").is_dir():
        study_directory = study_directory / "part_2"

sys.path.insert(0, str(study_directory.parent / "tokamak_dagmc"))
from workflow import load_config, nuclear_data_path, write_json

# %% [markdown]
# ## Read the saved spectrum
#
# Divide the entries in each bin by its width in $\log_{10}(E)$ so bins of
# different widths can be compared. The underflow bin starts at zero energy
# and is omitted from the log plot.

# %%
outputs_directory = study_directory / "outputs"
spectrum_filename = "C_tf_neutron_spectrum.csv"
if spectrum_run_name is None:
    spectrum_files = list(outputs_directory.glob(f"*/{spectrum_filename}"))
    if not spectrum_files:
        raise FileNotFoundError(f"No {spectrum_filename} found in {outputs_directory}.")
    spectrum_path = max(spectrum_files, key=lambda path: (path.stat().st_mtime_ns, path))
else:
    spectrum_path = outputs_directory / spectrum_run_name / spectrum_filename

with spectrum_path.open(newline="") as stream:
    rows = list(csv.DictReader(stream))
case_labels = list(dict.fromkeys(row["case"] for row in rows))
if not case_labels:
    raise ValueError(f"No spectrum data in {spectrum_path}.")
case_label = case_labels[0] if spectrum_case is None else spectrum_case
if case_label not in case_labels:
    raise ValueError(f"Case {case_label!r} not found. Available cases: {', '.join(case_labels)}")

low_eV, high_eV, entries = np.array([
    (float(row["energy_low_eV"]), float(row["energy_high_eV"]), float(row["entries_per_source_neutron"]))
    for row in rows if row["case"] == case_label and float(row["energy_low_eV"]) > 0
]).T
energy_edges_eV = np.r_[low_eV, high_eV[-1]]
entries_per_decade = entries / np.log10(high_eV / low_eV)
plot_limits_eV = energy_limits_eV or (energy_edges_eV[0], energy_edges_eV[-1])
visible_bins = np.flatnonzero((high_eV > plot_limits_eV[0]) & (low_eV < plot_limits_eV[1]))
if not visible_bins.size or not 0 < plot_limits_eV[0] < plot_limits_eV[1]:
    raise ValueError("Choose positive, increasing energy limits that overlap the spectrum.")
first_bin = visible_bins[0]
last_bin = visible_bins[-1] + 1

# %% [markdown]
# ## Calculate the copper and SS316 capture curves
#
# Read the SS316 isotope mix from the all-steel case's `materials.xml`. For
# the alloy, OpenMC sums the isotope cross sections using their atom densities
# $N_i$. Dividing by the total atom density gives the cross section in barns
# per alloy atom, $\sigma(E) = \sum_i N_i\sigma_i(E)/\sum_i N_i$. OpenMC uses
# natural isotope fractions directly for elemental copper. MT 102 selects
# radiative capture, and the data use the library temperature nearest 294 K
# for the room-temperature coils.

# %%
input_directory = spectrum_path.parent / "cases"
ss316_materials_path = input_directory / "C_tf_ss316" / "materials.xml"
if not ss316_materials_path.is_file():
    # The combined spectrum diagnostic prefixes the case name with its geometry.
    geometry = case_label.split(",", 1)[0].lower()
    ss316_materials_path = input_directory / f"{geometry}_C_tf_ss316" / "materials.xml"
materials = openmc.Materials.from_xml(ss316_materials_path)
ss316 = next(material for material in materials if material.name == "tf_coils")
ss316_atom_density = sum(ss316.get_nuclide_atom_densities().values())
cross_sections = nuclear_data_path(load_config())
temperature_K = ss316.temperature or 294.0
capture_mt = 102

cu_energy_eV, cu_xs = calculate_cexs("Cu", [capture_mt], temperature_K, cross_sections=cross_sections)
ss316_energy_eV, ss316_xs = calculate_cexs(ss316, [capture_mt], temperature_K, cross_sections=cross_sections)
cu_capture_b = cu_xs[0]
ss316_capture_b = ss316_xs[0] / ss316_atom_density

# %% [markdown]
# ## Overlay the spectrum and cross sections
#
# Read the step curve on the left axis and the capture curves on the right.
# Shading marks the 1–100 keV band. The entry spectrum shows which neutron
# energies reach the coils. Reaction rates also depend on the flux inside the
# coils and the material's atom density.

# %%
figure, spectrum_axis = plt.subplots(figsize=(9, 5.2), layout="constrained")
capture_axis = spectrum_axis.twinx()
capture_axis.set_zorder(0)
spectrum_axis.set_zorder(1)
spectrum_axis.patch.set_visible(False)

spectrum_axis.set(xscale="log", yscale="log", xlim=plot_limits_eV,
                  xlabel="Neutron energy [eV]",
                  ylabel="TF-entry neutron spectrum\n[entries per source neutron per energy decade]",
                  title=f"TF-entry neutron spectrum and capture · {case_label}")
capture_axis.set(yscale="log", ylabel="Radiative capture cross section [barns per atom]")
for label, energy_eV, capture_b, color in (
    ("Copper capture", cu_energy_eV, cu_capture_b, "#b45122"),
    ("SS316 capture", ss316_energy_eV, ss316_capture_b, "#2a6f97"),
):
    visible = (energy_eV >= plot_limits_eV[0]) & (energy_eV <= plot_limits_eV[1])
    capture_axis.plot(energy_eV[visible], capture_b[visible], color=color, lw=1.0, label=label)
capture_axis.axvspan(1e3, 1e5, color="#e9d8a6", alpha=0.38, zorder=0, label="1–100 keV")

visible_entries = entries_per_decade[first_bin:last_bin]
spectrum_axis.stairs(np.where(visible_entries > 0, visible_entries, np.nan),
                     energy_edges_eV[first_bin:last_bin + 1], baseline=None,
                     color="#24272c", lw=1.8, label="TF-entry spectrum")
spectrum_axis.grid(axis="y", which="major", alpha=0.23)
spectrum_handles, spectrum_labels = spectrum_axis.get_legend_handles_labels()
capture_handles, capture_labels = capture_axis.get_legend_handles_labels()
figure.legend(spectrum_handles + capture_handles, spectrum_labels + capture_labels,
              loc="outside lower center", ncol=4, frameon=False)

timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
plot_directory = outputs_directory / f"tf_spectrum_capture_{timestamp}"
plot_directory.mkdir()
figure_path = plot_directory / "tf_spectrum_capture.png"
figure.savefig(figure_path, dpi=190)
write_json(plot_directory / "run_settings.json", {
    "spectrum_csv": str(spectrum_path.relative_to(study_directory)),
    "spectrum_case": case_label,
    "ss316_materials_xml": str(ss316_materials_path.relative_to(study_directory)),
    "cross_sections": cross_sections,
    "temperature_K": temperature_K,
    "energy_limits_eV": [float(limit) for limit in plot_limits_eV],
})
print(f"Saved {figure_path}")
if in_notebook:
    plt.show()
