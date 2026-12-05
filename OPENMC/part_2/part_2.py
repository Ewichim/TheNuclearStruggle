# %% [markdown]
# # Part 2: helium, damage, heating, and tritium breeding at 200 MW
#
# Part 2 uses the Part 1c model (`../first_wall_flux/`): the same validated 3D
# DAGMC geometry, the same D–T plasma source, and the same baseline materials.
# Each assignment question has its own section, and each section changes one
# thing from the baseline:
#
# | Section | Question | What changes | Result |
# | --- | --- | --- | --- |
# | A (2a) | Helium made in the SS316 vacuum vessel | nothing (baseline) | appm per full-power year (FPY) |
# | B (2b) | Damage to the tungsten first wall | blanket: Pb–17Li vs FLiBe | dpa per FPY |
# | C (2c) | Prompt nuclear heating of the TF magnet | TF fill: SS316 vs 50% SS316 + 50% Cu; photons on | W |
# | D (2d) | Tritium breeding ratio (TBR) | blanket liquid and its Li-6 fraction | TBR and an R–Z map |
#
# **How the notebook is organised.** First comes the shared setup used by every
# section: run settings, normalization, geometry, materials, cases, source, and
# transport settings. Then each section has four steps:
#
# 1. **Cases and tallies**: what changed, what is counted, and the input files.
# 2. **Run**: one `openmc.run()` per case.
# 3. **Results**: read the statepoint, check it, convert to physical units, print with 1σ.
# 4. **Plot**: show the figure and save it.
#
# Headings marked *(files only)* just make folders and write files. They hold
# no physics and can be skipped when reading. Headings marked *(plot)* only
# draw figures.
#
# **How to run.** Select the ZClass kernel and run all cells, or run the shared
# setup and then one section at a time. `run_A` … `run_D` switch sections on
# and off. With the saved settings the notebook copies all nine finished
# cases (A–D) from the verified run `part2_20261203T184458404039Z` (500,000
# histories per case), so no transport runs and the notebook takes a few
# minutes. With `reuse_run_name = None` all nine cases run again, about an
# hour on 8 threads. OpenMC's batch-by-batch log is hidden (`output=False`);
# errors still stop the cell.
#
# Lengths are in cm and energies in eV (OpenMC units).
#
# ## Imports and folders *(files only)*
#
# Python packages, and the paths to this folder and to the checked geometry in
# `../tokamak_dagmc/`. `save_figure` saves a figure in the run folder and
# shows it in the notebook.

# %%
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import sys
import time
import warnings

import matplotlib
# A Jupyter kernel always loads ipykernel; a plain `python part_2.py` does not.
in_notebook = "ipykernel" in sys.modules
if not in_notebook:
    matplotlib.use("Agg")       # save figures without opening windows
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, to_rgb, to_rgba
from matplotlib.patches import Patch
import numpy as np
import openmc

try:
    STUDY_DIRECTORY = Path(__file__).resolve().parent
except NameError:
    # VS Code may start the notebook kernel at the workspace root.
    STUDY_DIRECTORY = Path.cwd()
    if (STUDY_DIRECTORY / "OPENMC" / "part_2").is_dir():
        STUDY_DIRECTORY = STUDY_DIRECTORY / "OPENMC" / "part_2"
    elif (STUDY_DIRECTORY / "part_2").is_dir():
        STUDY_DIRECTORY = STUDY_DIRECTORY / "part_2"
GEOMETRY_DIRECTORY = STUDY_DIRECTORY.parent / "tokamak_dagmc"
sys.path.insert(0, str(GEOMETRY_DIRECTORY))
sys.path.insert(0, str(STUDY_DIRECTORY))
from tf_spectrum import dagmc_tf_surface_ids, plot_tf_spectra, read_tf_spectrum, tf_entry_tally, write_tf_spectra
from workflow import load_config, nuclear_data_path, output_paths, require_validation, write_json


def save_figure(figure, path):
    """Save a figure in the run folder and show it in the notebook."""
    figure.savefig(path, dpi=150, bbox_inches="tight")
    if in_notebook:
        plt.show()
    plt.close(figure)


# %% [markdown]
# ## Run settings
#
# A **history** is one simulated source neutron, followed with everything it
# creates. Each case runs `batches × particles_per_batch` histories; the saved
# setting is 20 × 25,000 = **500,000 histories per case**, for all 9 cases.
#
# **How this was chosen.** A short pilot (2 × 10,000 histories per case, 8
# threads) measured about 12 s of start-up per case and these transport rates:
# 2,300–2,900 histories/s for the FLiBe cases, 700–1,200/s for Pb–17Li (lead
# scatters neutrons many times), and 1,200–1,400/s for the coupled
# neutron–photon cases in C. That adds up to about one hour for the notebook.
# Parts behind the blanket (the vessel in A, the TF magnet in C) get the
# fewest particles, so check their printed uncertainties first.
#
# Runs with fewer than 10,000 histories per case (for example 5 × 100 to test a
# change quickly) are labelled **PRELIMINARY** smoke tests.
#
# `ion_temperature_eV` is the assumed plasma ion temperature (10 keV, as in
# Part 1c). `enriched_li6_percent` is the enriched point for section D: Li-6
# atoms as a percentage of all lithium atoms (natural lithium is 7.59%).
#
# `run_A` … `run_D` choose which sections do anything. A section that is off
# prints a note and skips its cells.
#
# `run_name = None` starts a new folder `outputs/part2_<UTC time>/`. To add a
# section to an earlier run (for example after restarting the kernel), give
# that folder's name instead. Cases that already ran there with the same
# settings are then reused, not run again.
#
# `reuse_run_name` copies the finished cases of `reuse_sections` (inputs and
# statepoint) from an earlier run folder into the new one, so they are not run
# again. A copied statepoint is used only if its batches, particles, seed,
# photon setting, and tallies (names and number of bins) match this notebook;
# `export_case` checks this. The D mesh edges of the verified run are the same
# as in D1 (R = 200–510 cm by 10 cm, z = −300 to +300 cm by 20 cm).

# %%
batches = 20
particles_per_batch = 25_000
threads = 8
seed = 42
ion_temperature_eV = 10_000.0     # assumed uniform plasma ion temperature [eV]
enriched_li6_percent = 30.0       # section D: Li-6 atoms as % of all Li atoms

run_A = True
run_B = True
run_C = True
run_D = True

run_name = None                   # or e.g. "part2_20261203T120000000000Z"
reuse_run_name = "part2_20261203T184458404039Z"   # verified 500,000-history run; None runs every case
reuse_sections = ["A", "B", "C", "D"]

# Tiny runs only show that the workflow works; their numbers are labelled preliminary.
histories_per_case = batches * particles_per_batch
if histories_per_case < 10_000:
    result_label = f"PRELIMINARY smoke test, {histories_per_case:,} histories"
else:
    result_label = f"{histories_per_case:,} histories per case"
print(f"{batches} batches × {particles_per_batch:,} particles = {histories_per_case:,} histories per case "
      f"({result_label})")


# %% [markdown]
# ## Source normalization: neutrons per second
#
# OpenMC reports every tally **per source neutron**. To get physical rates we
# multiply by the number of neutrons the plasma makes each second. Each D–T
# reaction releases 17.6 MeV (3.5 MeV alpha + 14.1 MeV neutron) and one neutron:
#
# $$S = \frac{P_{\mathrm{fusion}}}{E_{\mathrm{reaction}}}\times 1
#     = \frac{200\times10^{6}\ \mathrm{W}}{17.6\times10^{6}\ \mathrm{eV}\times1.602\times10^{-19}\ \mathrm{J/eV}}
#     \approx 7.09\times10^{19}\ \mathrm{neutrons/s}.$$
#
# The 17.6 MeV only counts reactions. The transported neutrons are born near
# 14 MeV (see "Source").

# %%
fusion_power_MW = 200.0           # total D–T fusion power
energy_per_reaction_MeV = 17.6    # D + T -> He-4 (3.5 MeV) + n (14.1 MeV)
neutrons_per_reaction = 1
joules_per_reaction = energy_per_reaction_MeV * 1e6 * openmc.data.JOULE_PER_EV
neutrons_per_second = neutrons_per_reaction * fusion_power_MW * 1e6 / joules_per_reaction
print(f"{neutrons_per_second:.4e} neutrons/s at {fusion_power_MW:g} MW")


# %% [markdown]
# ## Geometry and volumes
#
# `require_validation` stops if the CAD or the mesh no longer match the checked
# model in `../tokamak_dagmc/`. Every CAD part has a **material tag**, and
# OpenMC fills it with the material of the same name: `first_wall`,
# `shielding` (the blanket region), `vacuum_vessel`, `tf_coils`, `cs_magnet`,
# `pf_coils`. The plasma (`Vacuum`) is void.
#
# Volumes come from the validated triangle mesh, which is the shape OpenMC
# tracks particles through. Sections A and B use them to turn tally totals into
# "per atom" answers. The geometry is built once and shared by every case;
# only the materials differ between cases.

# %%
config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
inspection = json.loads((geometry_paths["reports"] / "step_inspection.json").read_text())
cross_sections = nuclear_data_path(config)      # ENDF/B-VIII.1 copy in OPENMC/data/
openmc.config["cross_sections"] = cross_sections  # add_element() and openmc.run() use this copy

volume_cm3 = {}
plasma_cell_ids = []
for volume in validation["volume_mesh_checks"]:
    tag = volume["material"]
    volume_cm3[tag] = volume_cm3.get(tag, 0.0) + volume["signed_volume_cm3"]
    if tag == "Vacuum":
        plasma_cell_ids.append(volume["id"])
for tag, value in volume_cm3.items():
    print(f"{tag:>14}: {value:.5e} cm³ = {value / 1e6:7.3f} m³")

dagmc_universe = openmc.DAGMCUniverse(geometry_paths["dagmc"] / "tokamak.h5m")
geometry = openmc.Geometry(dagmc_universe.bounded_universe(
    bounded_type="box", boundary_type="vacuum", padding_distance=config["openmc"]["boundary_padding_cm"]))


# %% [markdown]
# ## Materials
#
# Each CAD region gets one **bulk fill**: a uniform mixture, with no internal
# layers, coolant channels, insulation, or REBCO tape. OpenMC fills each CAD
# part with the material whose name equals its tag, so every blanket liquid is
# named `shielding` (the blanket's tag) and both TF fills are named `tf_coils`.
# The assignment's choices come first; the rest follow the published ARC and
# SPARC designs.
#
# | CAD region (tag) | Bulk fill | Source |
# | --- | --- | --- |
# | First wall (`first_wall`) | Tungsten, 19.3 g/cm³ | Assignment 2b |
# | Blanket (`shielding`) | **FLiBe** (Li₂BeF₄) with natural Li as the baseline; Pb–17Li in B and D; enriched Li in D | ARC's all-liquid FLiBe blanket at ~900 K (Sorbom et al. 2015; Kuang et al. 2018); Pb–17Li from the assignment |
# | Vacuum vessel (`vacuum_vessel`) | SS316, 8.00 g/cm³ | Assignment 2a; composition PNNL-15870 Rev. 2. (ARC uses Inconel 718; the assignment takes precedence.) |
# | TF magnet (`tf_coils`) | 100% SS316, or 50% SS316 + 50% Cu by volume in C | Assignment 2c |
# | CS and PF (`cs_magnet`, `pf_coils`) | 50% SS316 + 50% Cu by volume, the same in every case | Stand-in for REBCO/copper cable in steel: the ARC winding pack is 45.9% Cu, 46.1% steel, 8% REBCO by area, with 316LN structure (Sorbom et al. 2015); SPARC's CS and PF are REBCO HTS coils (Creely et al. 2020) |
#
# **Blanket liquids at 900 K** (ARC's blanket outlet temperature):
#
# - FLiBe: ρ = 2413 − 0.488 T kg/m³ (Janz; recommended by Romatoski & Hu,
#   Ann. Nucl. Energy 109, 2017) → 1.97 g/cm³. Two of every 7 atoms are Li.
# - Pb–17Li: 83 atom% Pb, 17 atom% Li; ρ = 10520.35 − 1.19051 T kg/m³
#   (Mas de les Valls et al., J. Nucl. Mater. 376, 2008) → 9.45 g/cm³.
#
# **Enriched lithium.** `enrichment=` sets the Li-6 share of the lithium atoms
# in percent. The enriched liquid keeps the natural liquid's atoms per cm³, so
# enriching only swaps Li-7 atoms for Li-6 atoms.
#
# The liquids use 900 K cross sections, and FLiBe also uses the Li/Be/F
# thermal-scattering tables (OpenMC picks the nearest stored table, 923 K).
# Solids use room-temperature (294 K) data.
#
# Papers: Sorbom et al., Fusion Eng. Des. 100, 378 (2015), arXiv:1409.3540;
# Kuang et al., Fusion Eng. Des. 137, 221 (2018), arXiv:1809.10555;
# Creely et al., J. Plasma Phys. 86, 865860502 (2020). Copies of the relevant
# figures are in `../part_2_slab_comparison/references/`.

# %%
# First wall (assignment 2b)
tungsten = openmc.Material(name="first_wall")
tungsten.add_element("W", 1.0)
tungsten.set_density("g/cm3", 19.3)

# Vacuum vessel: SS316 weight fractions from PNNL-15870 Rev. 2, "Steel, Stainless 316" (assignment 2a)
vessel = openmc.Material(name="vacuum_vessel")
ss316_weight_fractions = {"Fe": 0.65345, "Cr": 0.17, "Ni": 0.12, "Mo": 0.025, "Mn": 0.02,
                          "Si": 0.01, "C": 0.0008, "P": 0.00045, "S": 0.0003}
for element, weight_fraction in ss316_weight_fractions.items():
    vessel.add_element(element, weight_fraction, "wo")
vessel.set_density("g/cm3", 8.00)

# Magnets. CS and PF are fixed; the TF fill is SS316 except in one case of section C.
copper = openmc.Material(name="copper")
copper.add_element("Cu", 1.0)
copper.set_density("g/cm3", 8.96)
cs_magnet = openmc.Material.mix_materials([vessel, copper], [0.5, 0.5], "vo", name="cs_magnet")
pf_magnet = openmc.Material.mix_materials([vessel, copper], [0.5, 0.5], "vo", name="pf_coils")
tf_ss316 = vessel.clone()
tf_ss316.name = "tf_coils"
tf_ss316_cu = openmc.Material.mix_materials([vessel, copper], [0.5, 0.5], "vo", name="tf_coils")

# Blanket liquids with natural lithium (densities at T = 900 K)
flibe_natural = openmc.Material(name="shielding")
flibe_natural.add_elements_from_formula("Li2BeF4")
flibe_natural.set_density("g/cm3", (2413.0 - 0.488 * 900.0) / 1000)

pbli_natural = openmc.Material(name="shielding")
pbli_natural.add_element("Pb", 83.0)
pbli_natural.add_element("Li", 17.0)
pbli_natural.set_density("g/cm3", (10520.35 - 1.19051 * 900.0) / 1000)

# Enriched lithium (section D): same atoms per cm³ as the natural liquid, Li-7 swapped for Li-6
flibe_enriched = openmc.Material(name="shielding")
flibe_enriched.add_elements_from_formula("Li2BeF4", enrichment=enriched_li6_percent,
                                         enrichment_target="Li6", enrichment_type="ao")
flibe_enriched.set_density("atom/b-cm", sum(flibe_natural.get_nuclide_atom_densities().values()))

pbli_enriched = openmc.Material(name="shielding")
pbli_enriched.add_element("Pb", 83.0)
pbli_enriched.add_element("Li", 17.0, enrichment=enriched_li6_percent, enrichment_target="Li6",
                          enrichment_type="ao")
pbli_enriched.set_density("atom/b-cm", sum(pbli_natural.get_nuclide_atom_densities().values()))

for liquid in (flibe_natural, flibe_enriched, pbli_natural, pbli_enriched):
    liquid.temperature = 900.0      # [K]
for flibe in (flibe_natural, flibe_enriched):
    # Slow neutrons scatter off Li, Be, and F bound in the molten salt, not off free atoms.
    for table in ("c_Li_in_FLiBe", "c_Be_in_FLiBe", "c_F_in_FLiBe"):
        flibe.add_s_alpha_beta(table)

for label, liquid in (("FLiBe, natural Li", flibe_natural), ("FLiBe, enriched Li", flibe_enriched),
                      ("Pb-17Li, natural Li", pbli_natural), ("Pb-17Li, enriched Li", pbli_enriched)):
    densities = liquid.get_nuclide_atom_densities()
    li6_share = densities["Li6"] / (densities["Li6"] + densities["Li7"])
    print(f"{label:>20}: {liquid.get_mass_density():.3f} g/cm³, Li-6 is {li6_share:.2%} of the Li atoms")
print(f"CS, PF, and 50/50 TF fill: {cs_magnet.get_mass_density():.3f} g/cm³")


# %% [markdown]
# ## Named cases
#
# A **case** is one set of materials that gets its own OpenMC run. Its inputs
# and statepoint go in `outputs/<run>/cases/<case_name>/`. Each name starts with
# the section that uses it, because each section counts different things
# (different tallies). Section C also turns on photon transport for its cases.
#
# | Case | Blanket | Li-6 in Li | TF fill |
# | --- | --- | --- | --- |
# | `A_flibe_natural` | FLiBe | natural (7.59%) | SS316 |
# | `B_pbli_natural`, `B_flibe_natural` | Pb–17Li, FLiBe | natural | SS316 |
# | `C_tf_ss316`, `C_tf_ss316_cu` | FLiBe | natural | SS316, or 50% SS316 + 50% Cu |
# | `D_flibe_natural`, `D_flibe_li30` | FLiBe | natural, 30% | SS316 |
# | `D_pbli_natural`, `D_pbli_li30` | Pb–17Li | natural, 30% | SS316 |
#
# The enriched names follow `enriched_li6_percent` (30 → `li30`). Each case
# also has a short `label` that the plots use instead of the case name.
#
# **Plot colours.** Every figure uses the same colour for each blanket liquid
# (FLiBe blue, Pb–17Li orange) and for each TF fill (100% SS316 grey, 50/50
# SS316 + Cu violet). Pb–17Li bars and the Cu-filled TF bars are also hatched,
# so the figures still read in black and white. The exact values ± 1σ are
# printed in each results cell.

# %%
natural_li6_percent = 100 * openmc.data.NATURAL_ABUNDANCE["Li6"]
enriched_name = f"li{enriched_li6_percent:g}"
natural_text = f"natural Li ({natural_li6_percent:.2f}% Li-6)"
enriched_text = f"enriched Li ({enriched_li6_percent:g}% Li-6)"

cases = {
    "A_flibe_natural": {"blanket": flibe_natural, "tf_magnet": tf_ss316, "label": f"FLiBe, {natural_text}",
                        "description": f"FLiBe, {natural_text}, TF 100% SS316"},
    "B_pbli_natural": {"blanket": pbli_natural, "tf_magnet": tf_ss316, "label": f"Pb–17Li, {natural_text}",
                       "description": f"Pb-17Li, {natural_text}, TF 100% SS316"},
    "B_flibe_natural": {"blanket": flibe_natural, "tf_magnet": tf_ss316, "label": f"FLiBe, {natural_text}",
                        "description": f"FLiBe, {natural_text}, TF 100% SS316"},
    "C_tf_ss316": {"blanket": flibe_natural, "tf_magnet": tf_ss316, "label": "TF 100% SS316",
                   "description": f"FLiBe, {natural_text}, TF 100% SS316, neutrons + photons"},
    "C_tf_ss316_cu": {"blanket": flibe_natural, "tf_magnet": tf_ss316_cu, "label": "TF 50% SS316 + 50% Cu",
                      "description": f"FLiBe, {natural_text}, TF 50% SS316 + 50% Cu, neutrons + photons"},
    "D_flibe_natural": {"blanket": flibe_natural, "tf_magnet": tf_ss316, "label": f"FLiBe, {natural_text}",
                        "description": f"FLiBe, {natural_text}, TF 100% SS316"},
    f"D_flibe_{enriched_name}": {"blanket": flibe_enriched, "tf_magnet": tf_ss316,
                                 "label": f"FLiBe, {enriched_text}",
                                 "description": f"FLiBe, {enriched_text}, TF 100% SS316"},
    "D_pbli_natural": {"blanket": pbli_natural, "tf_magnet": tf_ss316, "label": f"Pb–17Li, {natural_text}",
                       "description": f"Pb-17Li, {natural_text}, TF 100% SS316"},
    f"D_pbli_{enriched_name}": {"blanket": pbli_enriched, "tf_magnet": tf_ss316,
                                "label": f"Pb–17Li, {enriched_text}",
                                "description": f"Pb-17Li, {enriched_text}, TF 100% SS316"},
}
for case_name, case in cases.items():
    print(f"{case_name:>16}: {case['description']}")

# Plot colours (light fill + coloured outline) and hatching, the same in every figure
liquid_colors = {"FLiBe": "#257de0", "Pb–17Li": "#f47230"}
liquid_hatches = {"FLiBe": "", "Pb–17Li": "//"}
tf_colors = {"C_tf_ss316": "#666666", "C_tf_ss316_cu": "#6a4ce2"}
tf_hatches = {"C_tf_ss316": "", "C_tf_ss316_cu": "\\\\"}
steel_color = "#666666"                                     # SS316 vessel in A
error_bar_style = {"ecolor": "black", "elinewidth": 1.3, "capthick": 1.3}


# %% [markdown]
# ## Source (same as Part 1c)
#
# Neutrons are born uniformly in the plasma volume, fly off in random
# directions, and take their energies from OpenMC's thermal D–T spectrum at
# 10 keV (mean ≈ 14.08 MeV, σ ≈ 0.24 MeV; `reactants="DT"` because the
# default is D–D). OpenMC samples points in a cylinder around the plasma
# (radius ∝ r for uniform volume), keeps only those inside the plasma cell,
# and gives each neutron weight 1. Part 1c explains and plots this source.

# %%
for component in inspection["components"]:
    if component["file"] == "Plamsa.step":
        plasma_box = component["bbox_mm"]
lower = np.array(plasma_box["min"]) * config["units"]["imported_to_cm"]
upper = np.array(plasma_box["max"]) * config["units"]["imported_to_cm"]
center = (lower + upper) / 2
radius_cm = max(upper[0] - lower[0], upper[1] - lower[1]) / 2
space = openmc.stats.CylindricalIndependent(
    r=openmc.stats.PowerLaw(0.0, radius_cm, 1.0),     # p(r) ∝ r gives uniform volume
    phi=openmc.stats.Uniform(0.0, 2 * math.pi),
    z=openmc.stats.Uniform(lower[2], upper[2]),
    origin=(center[0], center[1], 0.0),
)
source_energy = openmc.stats.fusion_neutron_spectrum(ion_temp=ion_temperature_eV, reactants="DT")
source = openmc.IndependentSource(
    space=space, angle=openmc.stats.Isotropic(), energy=source_energy,
    constraints={"domains": [openmc.Cell(cell_id=cell_id) for cell_id in plasma_cell_ids],
                 "rejection_strategy": "resample"},
)
source.strength = 1.0
print(f"Birth spectrum: mean {source_energy.mean_value / 1e6:.4f} MeV, std dev {source_energy.std_dev / 1e6:.4f} MeV")


# %% [markdown]
# ## Transport settings (shared by every section)
#
# Fixed-source runs with the batches, particles, and seed chosen above.
# Temperatures use the nearest stored data within 30 K. A few lost particles
# are allowed because the CAD surface mesh is coarse. Photon transport is off
# here; section C switches it on for its own cases.
#
# The **tallies** (what OpenMC counts) are not here. Each section defines its
# own, next to the question it answers.

# %%
settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.source = source
settings.batches = batches
settings.particles = particles_per_batch
settings.seed = seed
settings.temperature = {"method": "nearest", "tolerance": 30.0}
settings.max_lost_particles = 10
settings.rel_max_lost_particles = 1e-6
settings.photon_transport = False
settings.output = {"summary": True, "tallies": False}
settings.statepoint = {"batches": [batches]}
settings.sourcepoint = {"write": False}


# %% [markdown]
# ## Run folder and export helper *(files only)*
#
# Makes `outputs/<run>/`, writes `run_settings.json`, and saves a copy of this
# script there. With `reuse_run_name` set, it first copies the finished cases
# of `reuse_sections` from that run into `outputs/<run>/cases/`.
#
# `export_case` writes one case's XML inputs to
# `outputs/<run>/cases/<case_name>/`. If that folder already has a statepoint
# made with the same settings and the same tallies (names and number of bins),
# it reuses it instead, and it refuses to overwrite a statepoint made with
# other settings.

# %%
if run_name is None:
    run_name = "part2_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
run_directory = STUDY_DIRECTORY / "outputs" / run_name
run_directory.mkdir(parents=True, exist_ok=True)

# Copy finished cases (inputs, summary, statepoint) from the earlier run; export_case checks them later
reused_cases = []
if reuse_run_name is not None:
    for case_name in cases:
        old_case_directory = STUDY_DIRECTORY / "outputs" / reuse_run_name / "cases" / case_name
        new_case_directory = run_directory / "cases" / case_name
        section = case_name.split("_")[0]
        if (section in reuse_sections and (old_case_directory / f"statepoint.{batches}.h5").is_file()
                and not new_case_directory.exists()):
            shutil.copytree(old_case_directory, new_case_directory)
            reused_cases.append(case_name)
            print(f"Copied {case_name} from outputs/{reuse_run_name}/cases/")

case_descriptions = {}
for case_name, case in cases.items():
    case_descriptions[case_name] = case["description"]
run_settings = {
    "openmc_version": openmc.__version__, "cross_sections": cross_sections,
    "h5m": str(geometry_paths["dagmc"] / "tokamak.h5m"), "h5m_sha256": validation["h5m_sha256"],
    "batches": batches, "particles_per_batch": particles_per_batch, "threads": threads, "seed": seed,
    "result_label": result_label, "sections_on": {"A": run_A, "B": run_B, "C": run_C, "D": run_D},
    "reuse_run_name": reuse_run_name, "reuse_sections": reuse_sections, "copied_cases": reused_cases,
    "ion_temperature_eV": ion_temperature_eV, "fusion_power_MW": fusion_power_MW,
    "energy_per_reaction_MeV": energy_per_reaction_MeV, "neutrons_per_second": neutrons_per_second,
    "enriched_li6_percent": enriched_li6_percent, "volumes_cm3": volume_cm3,
    "materials": {
        "first_wall": "W, 19.3 g/cm3 (assignment 2b)",
        "blanket": "FLiBe (2413 - 0.488 T)/1000 g/cm3 or Pb-17Li (10520.35 - 1.19051 T)/1000 g/cm3 at 900 K; "
                   "enriched liquids keep the natural atom density; FLiBe thermal scattering tables",
        "vacuum_vessel": "SS316, 8.00 g/cm3, PNNL-15870 Rev. 2 (assignment 2a)",
        "tf_coils": "SS316 or 50/50 SS316+Cu by volume (assignment 2c)",
        "cs_magnet_and_pf_coils": "50/50 SS316+Cu by volume, fixed (bulk stand-in for ARC/SPARC REBCO coils)",
    },
    "cases": case_descriptions,
}
write_json(run_directory / "run_settings.json", run_settings)
shutil.copy2(STUDY_DIRECTORY / "part_2.py", run_directory / "part_2.py")
print(f"Run folder: {run_directory}")


def export_case(case_name, materials, tallies, new_run_tallies=()):
    """Write one case's inputs, or reuse a statepoint that already has these settings and tallies."""
    case_directory = run_directory / "cases" / case_name
    statepoint_file = case_directory / f"statepoint.{batches}.h5"
    if statepoint_file.is_file():
        with openmc.StatePoint(statepoint_file, autolink=False) as statepoint:
            reusable = (statepoint.n_particles == particles_per_batch and statepoint.seed == seed
                        and statepoint.photon_transport == settings.photon_transport)
            saved_bins = {}
            for saved_tally in statepoint.tallies.values():
                saved_bins[saved_tally.name] = saved_tally.num_filter_bins
        for tally in tallies:
            # Same tally name and the same number of bins (a changed mesh has a different number)
            if saved_bins.get(tally.name) != tally.num_filter_bins:
                reusable = False
        if reusable:
            print(f"   reusing the statepoint already in {case_directory}")
            return
    if any(case_directory.glob("statepoint.*.h5")):
        raise RuntimeError(f"{case_directory} already has a statepoint made with other settings or tallies. "
                           "Set run_name = None (and reuse_run_name = None) to run every case again.")
    materials.cross_sections = cross_sections
    openmc.Model(geometry, materials, settings, openmc.Tallies([*tallies, *new_run_tallies])).export_to_xml(case_directory)
    print(f"   inputs written to {case_directory}")


# %% [markdown]
# ## Geometry slice *(plot)*
#
# A vertical cut through the validated geometry at y = 0 (the OpenMC slice
# saved with the checked mesh), labelled with the Part 2 fills. Going outwards
# at the midplane: plasma → empty gap → tungsten first wall → blanket → SS316
# vessel → gap → TF magnet.

# %%
plot_report = json.loads((geometry_paths["reports"] / "openmc_plots.json").read_text())
if plot_report.get("h5m_sha256") != validation["h5m_sha256"]:
    raise RuntimeError("The saved geometry slice does not match the checked mesh.")
for plot in openmc.Plots.from_xml(geometry_paths["plots"] / "plots.xml"):
    if plot.filename == "tokamak_xz_raw":
        xz_plot = plot
slice_image = mpimg.imread(geometry_paths["plots"] / "tokamak_xz_raw.png")
slice_extent = (xz_plot.origin[0] - xz_plot.width[0] / 2, xz_plot.origin[0] + xz_plot.width[0] / 2,
                xz_plot.origin[2] - xz_plot.width[1] / 2, xz_plot.origin[2] + xz_plot.width[1] / 2)

color_for_tag = {component["tag"]: component["color"] for component in config["components"]}
fill_labels = {
    "Vacuum": "Plasma (void; neutrons born here)",
    "first_wall": "First wall: tungsten",
    "shielding": "Blanket: FLiBe or Pb–17Li (by case)",
    "vacuum_vessel": "Vacuum vessel: SS316",
    "tf_coils": "TF magnet: SS316 or 50/50 SS316+Cu (by case)",
    "cs_magnet": "CS: 50/50 SS316+Cu (fixed)",
    "pf_coils": "PF coils: 50/50 SS316+Cu (fixed)",
}

figure, axis = plt.subplots(figsize=(10, 8))
axis.imshow(slice_image, extent=slice_extent, interpolation="nearest")
axis.set(xlabel="x [cm] (right half: major radius R)", ylabel="z [cm]", title="Part 2 geometry at y = 0")
handles = []
for tag, label in fill_labels.items():
    handles.append(Patch(color=color_for_tag[tag], label=label))
handles.append(Patch(color="#f2f2f2", label="Void"))
axis.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=False, fontsize=9)
save_figure(figure, run_directory / "geometry_slice.png")


# %% [markdown]
# ## A — Helium in the SS316 vacuum vessel (2a)
#
# **What changed:** nothing; this is the baseline. FLiBe blanket with natural
# lithium, SS316 vessel, 100% SS316 TF fill, neutrons only.
#
# Fast neutrons knock alpha particles out of the steel nuclei (mostly Ni, Fe,
# Cr), for example by (n,α) reactions. Each alpha stops and becomes a helium
# atom. Over one full-power year, in atomic parts per million of the whole vessel:
#
# $$\mathrm{He\ [appm]} = \frac{(\mathrm{He\ atoms\ per\ source\ neutron})\times N_{\mathrm{FPY}}}
#   {N_{\mathrm{vessel\ atoms}}}\times10^{6},\qquad N_{\mathrm{FPY}} = S\times(365\times86400\ \mathrm{s}),$$
#
# with $N_{\mathrm{vessel\ atoms}}$ = SS316 atoms per cm³ × validated vessel
# volume. The composition stays fresh for the whole year, so the two-step
# Ni-58 → Ni-59 → (n,α) path and helium from decay are not included.
#
# ### A1. Cases and tallies
#
# One tally, `vessel_helium`: neutron reactions in the vessel material, scoring
# `He4-production` and `He3-production` (helium atoms made per source neutron).

# %%
cases_A = ["A_flibe_natural"]

vessel_helium = openmc.Tally(name="vessel_helium")
vessel_helium.filters = [openmc.MaterialFilter([vessel]), openmc.ParticleFilter(["neutron"])]
vessel_helium.scores = ["He4-production", "He3-production"]

settings.photon_transport = False
if run_A:
    for case_name in cases_A:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        materials = openmc.Materials([tungsten, case["blanket"], vessel, case["tf_magnet"], cs_magnet, pf_magnet])
        export_case(case_name, materials, [vessel_helium])
else:
    print("Section A is off (run_A = False): its run, results, and plot cells do nothing.")

# %% [markdown]
# ### A2. Run OpenMC

# %%
if run_A:
    for case_name in cases_A:
        if not (run_directory / "cases" / case_name / f"statepoint.{batches}.h5").is_file():
            start_time = time.time()
            openmc.run(cwd=run_directory / "cases" / case_name, threads=threads, output=False)
            print(f"{case_name}: transport took {time.time() - start_time:.0f} s")

# %% [markdown]
# ### A3. Results
#
# Both helium isotopes are shown with their 1σ statistical uncertainty. The
# total's 1σ is the sum of the two, a safe upper bound because both come from
# the same histories. The numbers are also saved to `A_results.csv`.

# %%
if run_A:
    case_name = cases_A[0]
    with openmc.StatePoint(run_directory / "cases" / case_name / f"statepoint.{batches}.h5",
                           autolink=False) as statepoint:
        tally = statepoint.get_tally(name="vessel_helium")
        he4_per_source, he3_per_source = tally.mean.ravel()      # helium atoms per source neutron
        he4_std, he3_std = tally.std_dev.ravel()

    # Atoms in the vessel = (atoms per barn-cm) × 1e24 × validated vessel volume [cm³]
    vessel_atoms = sum(vessel.get_nuclide_atom_densities().values()) * 1e24 * volume_cm3["vacuum_vessel"]
    neutrons_per_FPY = neutrons_per_second * 365 * 24 * 3600
    appm_per_FPY = neutrons_per_FPY / vessel_atoms * 1e6        # per source neutron -> appm per FPY
    helium_A = {
        "He-4": (he4_per_source * appm_per_FPY, he4_std * appm_per_FPY),
        "He-3": (he3_per_source * appm_per_FPY, he3_std * appm_per_FPY),
        "total": ((he4_per_source + he3_per_source) * appm_per_FPY, (he4_std + he3_std) * appm_per_FPY),
    }
    print(f"{result_label}: {cases[case_name]['description']}")
    print(f"SS316 vessel: {vessel_atoms:.4e} atoms; {neutrons_per_FPY:.4e} source neutrons per FPY")
    for isotope, (value, sigma) in helium_A.items():
        print(f"   {isotope:>5}: {value:.4g} ± {sigma:.2g} appm per FPY (whole-vessel average, 1σ)")

    # Save the numbers (files only)
    with (run_directory / "A_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "description", "quantity", "value", "std_dev", "unit", "histories", "label"])
        for isotope, (value, sigma) in helium_A.items():
            writer.writerow([case_name, cases[case_name]["description"], f"vessel helium {isotope}",
                             value, sigma, "appm/FPY", histories_per_case, result_label])

# %% [markdown]
# ### A4. Plot *(plot)*
#
# One point per quantity with its 1σ error bar, on a log axis because He-3 is
# about a million times smaller than He-4. The small label beside each point
# repeats the value printed in A3.

# %%
if run_A:
    helium_names = ["He-4", "He-3", "total"]
    figure, axis = plt.subplots(figsize=(6, 4))
    for position, isotope in enumerate(helium_names):
        value, sigma = helium_A[isotope]
        axis.errorbar(position, value, yerr=sigma, fmt="o", color=steel_color, markersize=5,
                      elinewidth=1, capsize=3)
        axis.annotate(f"{value:.3g}", (position, value), xytext=(8, 0), textcoords="offset points",
                      va="center", fontsize=8)
    axis.set_xticks(range(len(helium_names)), helium_names)
    axis.set_xlim(-0.5, len(helium_names) - 0.3)       # room on the right for the last label
    axis.set_yscale("log")
    axis.set(ylabel="Helium [appm per full-power year]",
             title=f"A: helium in the SS316 vessel (±1σ)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    save_figure(figure, run_directory / "A_vessel_helium.png")


# %% [markdown]
# ## B — Damage to the tungsten first wall (2b)
#
# **What changed from A:** the blanket liquid. Pb–17Li and FLiBe, both with
# natural lithium; the same tungsten wall, SS316 vessel, and 100% SS316 TF fill.
#
# A neutron that hits a tungsten nucleus makes it recoil and knock neighbours
# out of place. The NRT model turns the recoil energy that goes into moving
# atoms (the **damage energy**) into displacements, with the tungsten
# displacement threshold $E_d$ = 90 eV (ASTM E521):
#
# $$\mathrm{dpa} = \frac{(\mathrm{damage\ eV\ per\ source\ neutron})\times\dfrac{0.8}{2E_d}\times N_{\mathrm{FPY}}}
#   {N_{\mathrm{W\ atoms}}}.$$
#
# This is an average over the whole 3 cm wall. The blanket sits behind the
# wall, so it can only change the damage through neutrons it sends back.
#
# ### B1. Cases and tallies
#
# One tally, `first_wall_damage`: neutron reactions in the tungsten, scoring
# `damage-energy` (eV per source neutron).

# %%
cases_B = ["B_pbli_natural", "B_flibe_natural"]

first_wall_damage = openmc.Tally(name="first_wall_damage")
first_wall_damage.filters = [openmc.MaterialFilter([tungsten]), openmc.ParticleFilter(["neutron"])]
first_wall_damage.scores = ["damage-energy"]

settings.photon_transport = False
if run_B:
    for case_name in cases_B:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        materials = openmc.Materials([tungsten, case["blanket"], vessel, case["tf_magnet"], cs_magnet, pf_magnet])
        export_case(case_name, materials, [first_wall_damage])
else:
    print("Section B is off (run_B = False): its run, results, and plot cells do nothing.")

# %% [markdown]
# ### B2. Run OpenMC

# %%
if run_B:
    for case_name in cases_B:
        if not (run_directory / "cases" / case_name / f"statepoint.{batches}.h5").is_file():
            start_time = time.time()
            openmc.run(cwd=run_directory / "cases" / case_name, threads=threads, output=False)
            print(f"{case_name}: transport took {time.time() - start_time:.0f} s")

# %% [markdown]
# ### B3. Results
#
# Each case gets its own 1σ from its own statepoint. Both cases use the **same
# seed**, so they start from the same random numbers and their results are
# correlated. The independent-run formula $\sqrt{\sigma_1^2+\sigma_2^2}$ is
# therefore not valid for their difference, and a paired estimate would need
# batch-by-batch values that the statepoints do not keep. The difference and
# percentage change are reported **without** a σ of their own; compare them
# with the per-case 1σ instead. The numbers are also saved to `B_results.csv`
# (the difference row leaves `std_dev` empty).

# %%
if run_B:
    tungsten_atoms = sum(tungsten.get_nuclide_atom_densities().values()) * 1e24 * volume_cm3["first_wall"]
    neutrons_per_FPY = neutrons_per_second * 365 * 24 * 3600
    displacement_energy_eV = 90.0                                   # tungsten, ASTM E521
    dpa_per_damage_eV = 0.8 / (2 * displacement_energy_eV) * neutrons_per_FPY / tungsten_atoms
    print(f"Tungsten first wall: {tungsten_atoms:.4e} atoms")

    dpa_B = {}
    for case_name in cases_B:
        with openmc.StatePoint(run_directory / "cases" / case_name / f"statepoint.{batches}.h5",
                               autolink=False) as statepoint:
            tally = statepoint.get_tally(name="first_wall_damage")
            damage_eV = tally.mean.ravel()[0]                       # damage energy per source neutron
            damage_std_eV = tally.std_dev.ravel()[0]
        dpa_B[case_name] = (damage_eV * dpa_per_damage_eV, damage_std_eV * dpa_per_damage_eV)
        print(f"{case_name:>16}: {dpa_B[case_name][0]:.4g} ± {dpa_B[case_name][1]:.2g} dpa per FPY (1σ)")

    # Same seed in both cases: no independent-run σ for the difference (see above)
    difference = dpa_B["B_flibe_natural"][0] - dpa_B["B_pbli_natural"][0]
    percent_change_B = 100 * difference / dpa_B["B_pbli_natural"][0]
    print(f"FLiBe - Pb-17Li: {difference:+.3g} dpa per FPY ({percent_change_B:+.1f}% relative to Pb-17Li); "
          f"same seed, so no σ is given for the difference ({result_label})")

    # Save the numbers (files only)
    with (run_directory / "B_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "description", "quantity", "value", "std_dev", "unit", "histories", "label"])
        for case_name in cases_B:
            writer.writerow([case_name, cases[case_name]["description"], "first wall dpa",
                             dpa_B[case_name][0], dpa_B[case_name][1], "dpa/FPY", histories_per_case, result_label])
        writer.writerow(["B_flibe_natural - B_pbli_natural",
                         "difference; same seed, so no independent-run std_dev", "first wall dpa",
                         difference, "", "dpa/FPY", histories_per_case, result_label])

# %% [markdown]
# ### B4. Plot *(plot)*
#
# One bar per blanket, with each case's own 1σ cap. The 1σ is only about 0.1%
# of the value, so the two cap lines of each error bar sit on top of each
# other; the printed value ± 1σ gives the size. The note at the top gives the
# change from Pb–17Li to FLiBe (no σ, see B3).

# %%
if run_B:
    figure, axis = plt.subplots(figsize=(6.5, 5))
    for position, (case_name, liquid) in enumerate((("B_pbli_natural", "Pb–17Li"), ("B_flibe_natural", "FLiBe"))):
        value, sigma = dpa_B[case_name]
        color = liquid_colors[liquid]
        axis.bar(position, value, width=0.55, facecolor=to_rgba(color, 0.15), edgecolor=color, linewidth=2,
                 hatch=liquid_hatches[liquid], yerr=sigma, capsize=12, error_kw=error_bar_style)
        axis.annotate(f"{value:.3f} ± {sigma:.3f}", (position, value + sigma), xytext=(0, 6),
                      textcoords="offset points", ha="center", fontsize=10)
    axis.set_xticks([0, 1], [cases["B_pbli_natural"]["label"].replace(", ", "\n"),
                             cases["B_flibe_natural"]["label"].replace(", ", "\n")])
    axis.set_ylim(0, 1.25 * max(dpa_B["B_pbli_natural"][0], dpa_B["B_flibe_natural"][0]))
    axis.text(0.5, 0.95, f"FLiBe − Pb–17Li = {difference:+.3f} dpa per FPY ({percent_change_B:+.1f}%)",
              transform=axis.transAxes, ha="center", va="top", fontsize=10)
    axis.set(ylabel="Wall-average damage [dpa per FPY]",
             title=f"B: tungsten first wall, 200 MW, 1 FPY (±1σ per case)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
    save_figure(figure, run_directory / "B_first_wall_dpa.png")


# %% [markdown]
# ## C — Prompt nuclear heating of the TF magnet (2c)
#
# **What changed from A:** the TF fill, and photons are now transported. The
# blanket stays FLiBe with natural lithium. The TF magnet is either 100% SS316
# or a uniform 50% SS316 + 50% copper mix by volume (8.48 g/cm³).
#
# "Prompt" heat is deposited while the plasma burns. Neutrons heat the magnet
# through recoiling nuclei and charged particles from reactions. Gamma rays,
# made when neutrons are captured or scatter inelastically, heat it through
# the electrons (and electron–positron pairs) they set moving.
#
# **Where OpenMC books the photon heat.** OpenMC does not follow those
# electrons and positrons as separate particles. With its default
# thick-target bremsstrahlung treatment it handles each one at its birth
# site: it makes the bremsstrahlung (and, for a positron, the two 0.511 MeV
# annihilation) photons and deposits the rest of the energy right there, as
# part of the **photon's** collision. So in the saved statepoints all of the
# **photon-related** heat is in the **photon** bin, and the electron and
# positron bins are exactly zero (checked in C3). Photon-related heat is still
# computed as photon + electron + positron, which here equals the photon bin.
# Power in watts:
#
# $$P = (\mathrm{eV\ per\ source\ neutron})\times S\times1.602\times10^{-19}\ \mathrm{J/eV}.$$
#
# ### C1. Cases and tallies
#
# Coupled neutron–photon transport is switched on for these cases. The two heating tallies
# on each case's TF fill use the **analog** estimator (energy deposited
# at each collision), because the photon files in this library have no heating
# numbers:
#
# - `tf_heating`: all heat deposited in the TF magnet (eV per source neutron);
# - `tf_heating_by_particle`: the same heat split by the particle bin it is
#   booked under (neutron, photon, electron, positron).
# - `tf_neutron_entry_spectrum`: neutron crossings into the TF material by
#   energy. This diagnostic is included in new C runs.

# %%
cases_C = ["C_tf_ss316", "C_tf_ss316_cu"]

settings.photon_transport = True
if run_C:
    dagmc_volumes = validation["volume_mesh_checks"]
    tf_cell_ids = {volume["id"] for volume in dagmc_volumes if volume["material"] == "tf_coils"}
    tf_surface_ids = dagmc_tf_surface_ids(geometry_paths["dagmc"] / "tokamak.h5m", tf_cell_ids)
    outside_tf_cells = [volume["id"] for volume in dagmc_volumes if volume["material"] != "tf_coils"]
    # DAGMC assigns the next volume ID to its implicit complement (the void around the coils).
    outside_tf_cells.append(max(volume["id"] for volume in dagmc_volumes) + 1)
    for case_name in cases_C:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        tf_filter = openmc.MaterialFilter([case["tf_magnet"]])
        tf_heating = openmc.Tally(name="tf_heating")
        tf_heating.filters = [tf_filter]
        tf_heating.scores = ["heating"]
        tf_heating.estimator = "analog"
        tf_heating_by_particle = openmc.Tally(name="tf_heating_by_particle")
        tf_heating_by_particle.filters = [tf_filter,
                                          openmc.ParticleFilter(["neutron", "photon", "electron", "positron"])]
        tf_heating_by_particle.scores = ["heating"]
        tf_heating_by_particle.estimator = "analog"
        materials = openmc.Materials([tungsten, case["blanket"], vessel, case["tf_magnet"], cs_magnet, pf_magnet])
        tf_neutron_entry = tf_entry_tally(case["tf_magnet"], outside_tf_cells, tf_surface_ids)
        export_case(case_name, materials, [tf_heating, tf_heating_by_particle], new_run_tallies=[tf_neutron_entry])
else:
    print("Section C is off (run_C = False): its run, results, and plot cells do nothing.")
settings.photon_transport = False

# %% [markdown]
# ### C2. Run OpenMC

# %%
if run_C:
    for case_name in cases_C:
        if not (run_directory / "cases" / case_name / f"statepoint.{batches}.h5").is_file():
            start_time = time.time()
            openmc.run(cwd=run_directory / "cases" / case_name, threads=threads, output=False)
            print(f"{case_name}: transport took {time.time() - start_time:.0f} s")

# %% [markdown]
# ### C3. Checks and results
#
# First, three checks on each saved statepoint (the cell stops if one fails):
#
# 1. **Photon transport** was on when the statepoint was made.
# 2. **TF material filter**: both heating tallies filter on exactly one
#    material, and in that case's own `materials.xml` it is the `tf_coils`
#    fill with the expected density and copper content (8.00 g/cm³ without Cu,
#    or 8.48 g/cm³ with Cu).
# 3. **Particle split = total**: the four particle bins add up to the total
#    tally. Both tallies score the same collisions, so they agree to rounding
#    (relative difference ≲ 1e-12).
#
# The electron and positron bins are printed too; they are zero (see C1), so
# photon-related heat = the photon bin, and its 1σ is the photon bin's 1σ.
# The total has its own tally and 1σ.
#
# Both cases use the same seed, so, as in B, the percentage change in the
# total is given without a σ of its own; each case keeps its own 1σ. The
# checks are saved to `C_checks.csv` and the heating (in W) to `C_results.csv`.

# %%
if run_C:
    watts_per_eV_per_source = neutrons_per_second * openmc.data.JOULE_PER_EV    # 1 eV per source neutron in W
    heating_C = {}
    bins_W_C = {}
    checks_C = []
    for case_name in cases_C:
        case_directory = run_directory / "cases" / case_name
        with openmc.StatePoint(case_directory / f"statepoint.{batches}.h5", autolink=False) as statepoint:
            photon_transport_on = statepoint.photon_transport
            total = statepoint.get_tally(name="tf_heating")
            total_eV, total_std_eV = total.mean.ravel()[0], total.std_dev.ravel()[0]
            total_material_ids = [int(material_id) for material_id in total.find_filter(openmc.MaterialFilter).bins]
            split = statepoint.get_tally(name="tf_heating_by_particle")
            split_material_ids = [int(material_id) for material_id in split.find_filter(openmc.MaterialFilter).bins]
            split_eV = {}                                     # particle bin -> (mean, std_dev) [eV per source]
            for particle, value, sigma in zip(split.find_filter(openmc.ParticleFilter).bins,
                                              split.mean.ravel(), split.std_dev.ravel()):
                split_eV[str(particle)] = (value, sigma)

        # Check 1: photons were transported
        if not photon_transport_on:
            raise RuntimeError(f"{case_name}: the statepoint was made without photon transport.")

        # Check 2: the filter holds one material, this case's TF fill
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")       # the saved material IDs repeat IDs already used above
            saved_materials = openmc.Materials.from_xml(case_directory / "materials.xml")
        if len(total_material_ids) != 1 or split_material_ids != total_material_ids:
            raise RuntimeError(f"{case_name}: the heating tallies do not filter on one and the same material.")
        for material in saved_materials:
            if material.id == total_material_ids[0]:
                filter_material = material
        expected_tf = cases[case_name]["tf_magnet"]
        filter_has_cu = "Cu63" in filter_material.get_nuclides()
        if (filter_material.name != "tf_coils"
                or abs(filter_material.get_mass_density() - expected_tf.get_mass_density()) > 1e-6
                or filter_has_cu != ("Cu63" in expected_tf.get_nuclides())):
            raise RuntimeError(f"{case_name}: the heating filter is not on this case's TF fill.")

        # Check 3: the particle bins add up to the total
        split_sum_eV = 0.0
        for value, sigma in split_eV.values():
            split_sum_eV += value
        split_difference = abs(split_sum_eV - total_eV) / total_eV
        if split_difference > 1e-9:
            raise RuntimeError(f"{case_name}: the particle split does not add up to the total heating.")

        bins_W_C[case_name] = {}
        for particle, (value, sigma) in split_eV.items():
            bins_W_C[case_name][particle] = (value * watts_per_eV_per_source, sigma * watts_per_eV_per_source)
        photon_related_eV = split_eV["photon"][0] + split_eV["electron"][0] + split_eV["positron"][0]
        photon_related_std_eV = split_eV["photon"][1] + split_eV["electron"][1] + split_eV["positron"][1]
        heating_C[case_name] = {
            "total": (total_eV * watts_per_eV_per_source, total_std_eV * watts_per_eV_per_source),
            "neutron": bins_W_C[case_name]["neutron"],
            "photon-related": (photon_related_eV * watts_per_eV_per_source,
                               photon_related_std_eV * watts_per_eV_per_source),
        }
        checks_C.append({
            "case": case_name, "photon_transport": photon_transport_on,
            "tf_filter_material_id": total_material_ids[0], "tf_filter_material_name": filter_material.name,
            "tf_filter_density_g_cm3": filter_material.get_mass_density(), "tf_filter_has_cu": filter_has_cu,
            "total_W": heating_C[case_name]["total"][0], "particle_bins_sum_W": split_sum_eV * watts_per_eV_per_source,
            "relative_difference": split_difference,
            "neutron_bin_W": bins_W_C[case_name]["neutron"][0], "photon_bin_W": bins_W_C[case_name]["photon"][0],
            "electron_bin_W": bins_W_C[case_name]["electron"][0], "positron_bin_W": bins_W_C[case_name]["positron"][0],
        })

        print(f"{case_name}: {cases[case_name]['description']}")
        print(f"   checks: photon transport on; filter = material {total_material_ids[0]} '{filter_material.name}' "
              f"({filter_material.get_mass_density():.2f} g/cm³, Cu: {filter_has_cu}); "
              f"particle bins - total = {split_difference:.1e} (relative)")
        for particle, (value, sigma) in bins_W_C[case_name].items():
            print(f"   {particle + ' bin':>15}: {value:.4g} ± {sigma:.2g} W")
        for part, (value, sigma) in heating_C[case_name].items():
            print(f"   {part:>15}: {value:.4g} ± {sigma:.2g} W (1σ)")

    # Same seed in both cases: no independent-run σ for the change
    percent_change_C = 100 * (heating_C["C_tf_ss316_cu"]["total"][0] / heating_C["C_tf_ss316"]["total"][0] - 1)
    print(f"Total TF heating, 50/50 SS316+Cu vs 100% SS316: {percent_change_C:+.1f}% (same seed, no σ for the change)")
    print(result_label)

    # Save the checks and the numbers (files only)
    with (run_directory / "C_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks_C[0]))
        writer.writeheader()
        for row in checks_C:
            writer.writerow(row)
    with (run_directory / "C_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "description", "quantity", "value", "std_dev", "unit", "histories", "label"])
        for case_name in cases_C:
            for part, (value, sigma) in heating_C[case_name].items():
                writer.writerow([case_name, cases[case_name]["description"], f"TF heating {part}",
                                 value, sigma, "W", histories_per_case, result_label])

# %% [markdown]
# ### C4. Plot: total TF heating *(plot)*
#
# The total prompt heat in each TF fill, in MW on a linear axis from zero,
# with each case's 1σ cap and the percentage change from the 100% SS316 fill.

# %%
if run_C:
    figure, axis = plt.subplots(figsize=(6.5, 5))
    for position, case_name in enumerate(cases_C):
        value_MW = heating_C[case_name]["total"][0] / 1e6
        sigma_MW = heating_C[case_name]["total"][1] / 1e6
        color = tf_colors[case_name]
        axis.bar(position, value_MW, width=0.55, facecolor=to_rgba(color, 0.15), edgecolor=color, linewidth=2,
                 hatch=tf_hatches[case_name], yerr=sigma_MW, capsize=12, error_kw=error_bar_style)
        value_text = f"{value_MW:.3f} ± {sigma_MW:.3f} MW"
        if case_name == "C_tf_ss316_cu":
            value_text += f"\n{percent_change_C:+.1f}% vs 100% SS316"
        axis.annotate(value_text, (position, value_MW + sigma_MW), xytext=(0, 6),
                      textcoords="offset points", ha="center", va="bottom", fontsize=10)
    axis.set_xticks(range(len(cases_C)), [cases[case_name]["label"] for case_name in cases_C])
    axis.set_ylim(0, 1.25 * heating_C["C_tf_ss316_cu"]["total"][0] / 1e6)
    axis.set(ylabel="Prompt TF heating, total [MW]",
             title=f"C: TF magnet nuclear heating at 200 MW, FLiBe blanket (±1σ per case)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
    save_figure(figure, run_directory / "C_tf_heating.png")

# %% [markdown]
# ### C5. Plot: neutron and photon-related parts *(plot)*
#
# Neutron heat and photon-related heat for the two TF fills, in MW with 1σ
# error bars. The two parts differ by more than a factor of ten, so the axis
# is logarithmic.
#
# **Photon-related = photon bin.** Photon heat reaches the magnet through the
# electrons and positrons that gamma rays set moving. OpenMC does not track
# those electrons and positrons; it deposits their energy where they are born,
# as part of the photon collision (see C1). The electron and positron bins are
# therefore zero (printed in C3), and zero cannot be drawn on a log axis, so
# the plot shows only the photon-related sum, which equals the photon bin.

# %%
if run_C:
    heating_parts = ["neutron", "photon-related"]
    figure, axis = plt.subplots(figsize=(5.5, 4))
    for case_name, offset, marker in (("C_tf_ss316", -0.08, "o"), ("C_tf_ss316_cu", 0.08, "s")):
        values_MW = []
        sigmas_MW = []
        for part in heating_parts:
            values_MW.append(heating_C[case_name][part][0] / 1e6)
            sigmas_MW.append(heating_C[case_name][part][1] / 1e6)
        positions = np.arange(len(heating_parts)) + offset
        axis.errorbar(positions, values_MW, yerr=sigmas_MW, fmt=marker, color=tf_colors[case_name],
                      markersize=5, elinewidth=1, capsize=3, label=cases[case_name]["label"])
    axis.set_xticks(range(len(heating_parts)), ["Neutron", "Photon-related"])
    axis.set_xlim(-0.5, len(heating_parts) - 0.5)
    axis.set_yscale("log")
    axis.set_ylim(0.1, 6)
    axis.set_yticks([0.1, 0.2, 0.5, 1, 2, 5], ["0.1", "0.2", "0.5", "1", "2", "5"])
    axis.minorticks_off()
    axis.set(ylabel="TF heating [MW]", title=f"C: TF heating by particle type (±1σ)\n{result_label}")
    axis.legend(fontsize=8)
    axis.grid(axis="y", alpha=0.3)
    save_figure(figure, run_directory / "C_tf_heating_components.png")


# %% [markdown]
# ### C6. Plot: neutron energies entering the TF coils *(plot)*
#
# The partial current counts each neutron crossing from another cell into a
# TF coil at its entry energy. A neutron that exits and comes back counts again.
# The plot gives the number of entries per source neutron per decade of energy.
# The shaded 1–100 keV band is useful for comparing with copper capture data.
# The spectrum by itself does not give the capture rate inside the coil.
# Older C statepoints still give the heating plots. With `run_name = None`,
# leave C out of `reuse_sections` to collect the spectrum in new C cases.

# %%
if run_C:
    tf_spectra = {}
    for case_name in cases_C:
        statepoint_file = run_directory / "cases" / case_name / f"statepoint.{batches}.h5"
        with openmc.StatePoint(statepoint_file, autolink=False) as statepoint:
            if any(tally.name == "tf_neutron_entry_spectrum" for tally in statepoint.tallies.values()):
                tf_spectra[cases[case_name]["label"]] = read_tf_spectrum(statepoint)
            else:
                print(f"{case_name}: TF entry spectrum is available from a fresh C run.")
    if tf_spectra:
        write_tf_spectra(run_directory / "C_tf_neutron_spectrum.csv", tf_spectra)
        figure = plot_tf_spectra(tf_spectra, f"Toroidal model, {result_label}")
        save_figure(figure, run_directory / "C_tf_neutron_spectrum.png")


# %% [markdown]
# ## D — Tritium breeding ratio (2d)
#
# **What changed from A:** the whole blanket region is filled with one liquid at
# a time, Pb–17Li or FLiBe, each with natural lithium and with
# `enriched_li6_percent` Li-6. The TF fill stays SS316.
#
# Tritium is bred by Li-6 + n → T + He-4 (+4.8 MeV, best with slow neutrons)
# and Li-7 + n → T + He-4 + n′ (needs fast neutrons). Every D–T reaction burns
# one tritium and makes one source neutron, so **tritium made per source
# neutron is the TBR**; no conversion is needed.
#
# ### D1. Cases and tallies
#
# Two tallies on each case's blanket liquid, neutrons only, scoring
# `H3-production` (tritium atoms per source neutron):
#
# - `blanket_tbr`: the whole blanket, which is the TBR;
# - `blanket_tbr_rz`: the same, split into rings around the machine axis,
#   **10 cm in R by 20 cm in z** (a cylindrical mesh with one azimuthal bin).
#   Each bin's value is its **contribution to the total TBR**, so the bins add
#   up to the TBR. Bigger rings hold more liquid, so this shows "where the
#   tritium comes from", not a density.
#
# **Mesh bounds.** The blanket spans R ≈ 208–502 cm and z ≈ −297 to +297 cm.
# The cell measures this from the blanket colour in the right half
# (x = R > 0) of the y = 0 geometry slice (pixels ≈ 1 cm), and stops if the
# mesh, R = 200–510 cm and z = −300 to +300 cm (31 × 30 bins), does not cover
# it. The definitive check comes in D3: if any blanket were outside the
# mesh, the bins would add up to less than the whole-blanket TBR. The
# outline from the same slice is drawn on the maps in D5.

# %%
cases_D_flibe = ["D_flibe_natural", f"D_flibe_{enriched_name}"]
cases_D_pbli = ["D_pbli_natural", f"D_pbli_{enriched_name}"]
cases_D = cases_D_flibe + cases_D_pbli

# Blanket pixels in the right half (x = R > 0) of the y = 0 slice, with pixel-centre coordinates.
# imshow puts the first image row at the top, so the rows are flipped to make z increase with the row.
n_rows, n_columns = slice_image.shape[:2]
pixel_r_cm = slice_extent[0] + (np.arange(n_columns) + 0.5) * (slice_extent[1] - slice_extent[0]) / n_columns
pixel_z_cm = slice_extent[2] + (np.arange(n_rows) + 0.5) * (slice_extent[3] - slice_extent[2]) / n_rows
blanket_pixels = np.all(np.abs(slice_image[::-1, :, :3] - to_rgb(color_for_tag["shielding"])) < 0.01, axis=2)
blanket_pixels[:, pixel_r_cm < 0] = False
blanket_r_cm = pixel_r_cm[blanket_pixels.any(axis=0)]
blanket_z_cm = pixel_z_cm[blanket_pixels.any(axis=1)]

r_edges_cm = np.arange(200.0, 511.0, 10.0)      # 10 cm in R: 200-510 cm, 31 bins
z_edges_cm = np.arange(-300.0, 301.0, 20.0)     # 20 cm in z: -300 to +300 cm, 30 bins
print(f"Blanket on the y = 0 slice: R = {blanket_r_cm.min():.1f}–{blanket_r_cm.max():.1f} cm, "
      f"z = {blanket_z_cm.min():.1f} to {blanket_z_cm.max():.1f} cm")
print(f"R–Z mesh: R = {r_edges_cm[0]:g}–{r_edges_cm[-1]:g} cm in {len(r_edges_cm) - 1} bins of "
      f"{r_edges_cm[1] - r_edges_cm[0]:g} cm; z = {z_edges_cm[0]:g} to {z_edges_cm[-1]:g} cm in "
      f"{len(z_edges_cm) - 1} bins of {z_edges_cm[1] - z_edges_cm[0]:g} cm")
if (r_edges_cm[0] > blanket_r_cm.min() or r_edges_cm[-1] < blanket_r_cm.max()
        or z_edges_cm[0] > blanket_z_cm.min() or z_edges_cm[-1] < blanket_z_cm.max()):
    raise RuntimeError("The R-Z mesh does not cover the whole blanket; widen r_edges_cm or z_edges_cm.")
rz_mesh = openmc.CylindricalMesh(r_grid=r_edges_cm, z_grid=z_edges_cm, phi_grid=(0.0, 2 * math.pi),
                                 name="blanket R-Z rings")

settings.photon_transport = False
if run_D:
    for case_name in cases_D:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        blanket_filter = openmc.MaterialFilter([case["blanket"]])
        neutrons = openmc.ParticleFilter(["neutron"])
        blanket_tbr = openmc.Tally(name="blanket_tbr")
        blanket_tbr.filters = [blanket_filter, neutrons]
        blanket_tbr.scores = ["H3-production"]
        blanket_tbr_rz = openmc.Tally(name="blanket_tbr_rz")
        blanket_tbr_rz.filters = [blanket_filter, openmc.MeshFilter(rz_mesh), neutrons]
        blanket_tbr_rz.scores = ["H3-production"]
        materials = openmc.Materials([tungsten, case["blanket"], vessel, case["tf_magnet"], cs_magnet, pf_magnet])
        export_case(case_name, materials, [blanket_tbr, blanket_tbr_rz])
else:
    print("Section D is off (run_D = False): its run, results, and plot cells do nothing.")

# %% [markdown]
# ### D1b. Check the R–Z bins *(plot)*
#
# The bin grid drawn over the right half of the geometry slice. The material
# filter keeps only scores inside the blanket (gold), so bins over the gap,
# wall, or vessel stay empty.

# %%
if run_D:
    figure, axis = plt.subplots(figsize=(6, 8))
    axis.imshow(slice_image, extent=slice_extent, interpolation="nearest")
    axis.vlines(r_edges_cm, z_edges_cm[0], z_edges_cm[-1], color="black", linewidth=0.3)
    axis.hlines(z_edges_cm, r_edges_cm[0], r_edges_cm[-1], color="black", linewidth=0.3)
    axis.set(xlim=(150, 650), ylim=(-420, 420), xlabel="Major radius R [cm]", ylabel="z [cm]",
             title=f"D: {r_edges_cm[1] - r_edges_cm[0]:g} cm × {z_edges_cm[1] - z_edges_cm[0]:g} cm "
                   "R–Z tally bins over the blanket (y = 0 cut)")
    save_figure(figure, run_directory / "D_rz_rings.png")

# %% [markdown]
# ### D2. Run OpenMC

# %%
if run_D:
    for case_name in cases_D:
        if not (run_directory / "cases" / case_name / f"statepoint.{batches}.h5").is_file():
            start_time = time.time()
            openmc.run(cwd=run_directory / "cases" / case_name, threads=threads, output=False)
            print(f"{case_name}: transport took {time.time() - start_time:.0f} s")

# %% [markdown]
# ### D3. Results and the bin-sum check
#
# The mesh bins are ordered with R changing fastest, so each map is reshaped to
# (z bins, R bins). Each bin keeps its own 1σ from the statepoint.
#
# **Check:** the bins must add up to the whole-blanket TBR from `blanket_tbr`.
# Both tallies score the same neutron tracks, and the mesh only splits each
# track at bin edges, so they agree to rounding (≲ 1e-12) when the mesh covers
# the whole blanket. Blanket outside the mesh would make the sum smaller. The
# cell stops if they differ by more than 1e-9. The bins' 1σ values are not
# added together, because neighbouring bins are correlated; the TBR's 1σ comes
# from its own tally.
#
# The TBR is saved to `D_results.csv`, the maps (each bin's TBR contribution
# and its 1σ) to `D_tbr_rz.csv`, and the check to `D_checks.csv`.

# %%
if run_D:
    n_r = len(r_edges_cm) - 1
    n_z = len(z_edges_cm) - 1
    tbr_D = {}
    tbr_maps_D = {}
    tbr_map_std_D = {}
    li6_percent_D = {}
    checks_D = []
    for case_name in cases_D:
        with openmc.StatePoint(run_directory / "cases" / case_name / f"statepoint.{batches}.h5",
                               autolink=False) as statepoint:
            total = statepoint.get_tally(name="blanket_tbr")
            tbr_D[case_name] = (total.mean.ravel()[0], total.std_dev.ravel()[0])
            rz_bins = statepoint.get_tally(name="blanket_tbr_rz")
            tbr_maps_D[case_name] = rz_bins.mean.ravel().reshape(n_z, n_r)
            tbr_map_std_D[case_name] = rz_bins.std_dev.ravel().reshape(n_z, n_r)
        densities = cases[case_name]["blanket"].get_nuclide_atom_densities()
        li6_percent_D[case_name] = 100 * densities["Li6"] / (densities["Li6"] + densities["Li7"])

        # Check: the R-Z bins add up to the whole-blanket TBR
        bin_sum = tbr_maps_D[case_name].sum()
        sum_difference = abs(bin_sum - tbr_D[case_name][0]) / tbr_D[case_name][0]
        if sum_difference > 1e-9:
            raise RuntimeError(f"{case_name}: the R-Z bins add up to {bin_sum:.6f}, not the TBR "
                               f"{tbr_D[case_name][0]:.6f}. Part of the blanket is outside the mesh.")
        checks_D.append({"case": case_name, "integrated_tbr": tbr_D[case_name][0],
                         "integrated_tbr_std_dev": tbr_D[case_name][1], "rz_bin_sum": bin_sum,
                         "relative_difference": sum_difference, "r_min_cm": r_edges_cm[0], "r_max_cm": r_edges_cm[-1],
                         "dr_cm": r_edges_cm[1] - r_edges_cm[0], "z_min_cm": z_edges_cm[0],
                         "z_max_cm": z_edges_cm[-1], "dz_cm": z_edges_cm[1] - z_edges_cm[0],
                         "bins_with_score": int((tbr_maps_D[case_name] > 0).sum())})
        print(f"{case_name:>16}: TBR {tbr_D[case_name][0]:.4f} ± {tbr_D[case_name][1]:.2g} (1σ); "
              f"R–Z bins add up to {bin_sum:.4f} (relative difference {sum_difference:.1e}); "
              f"largest bin {tbr_maps_D[case_name].max():.3g}")
    print(result_label)

    # Save the numbers (files only)
    with (run_directory / "D_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "description", "quantity", "value", "std_dev", "unit", "histories", "label"])
        for case_name in cases_D:
            writer.writerow([case_name, cases[case_name]["description"], "TBR", tbr_D[case_name][0],
                             tbr_D[case_name][1], "tritium per source neutron", histories_per_case, result_label])
    with (run_directory / "D_tbr_rz.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "r_low_cm", "r_high_cm", "z_low_cm", "z_high_cm", "tbr_contribution",
                         "tbr_contribution_std_dev"])
        for case_name in cases_D:
            for i_z in range(n_z):
                for i_r in range(n_r):
                    writer.writerow([case_name, r_edges_cm[i_r], r_edges_cm[i_r + 1], z_edges_cm[i_z],
                                     z_edges_cm[i_z + 1], tbr_maps_D[case_name][i_z, i_r],
                                     tbr_map_std_D[case_name][i_z, i_r]])
    with (run_directory / "D_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks_D[0]))
        writer.writeheader()
        for row in checks_D:
            writer.writerow(row)

# %% [markdown]
# ### D4. Plot: TBR against the Li-6 fraction *(plot)*
#
# Hollow markers with 1σ caps (circles FLiBe, squares Pb–17Li). The TBR 1σ is
# about 0.1–0.2%, so the caps are short; each point's value ± 1σ is written
# beside it. The dashed line is TBR = 1.

# %%
if run_D:
    figure, axis = plt.subplots(figsize=(7, 5))
    for liquid_cases, liquid, marker in ((cases_D_flibe, "FLiBe", "o"), (cases_D_pbli, "Pb–17Li", "s")):
        axis.errorbar([li6_percent_D[case_name] for case_name in liquid_cases],
                      [tbr_D[case_name][0] for case_name in liquid_cases],
                      yerr=[tbr_D[case_name][1] for case_name in liquid_cases],
                      fmt=marker + "-", color=liquid_colors[liquid], linewidth=1.5, markersize=9,
                      markerfacecolor="white", markeredgewidth=2, capsize=10, label=liquid, **error_bar_style)
        # Natural-Li value below its point (the lines rise to the right), enriched on the right
        axis.annotate(f"{tbr_D[liquid_cases[0]][0]:.3f} ± {tbr_D[liquid_cases[0]][1]:.3f}",
                      (li6_percent_D[liquid_cases[0]], tbr_D[liquid_cases[0]][0]), xytext=(0, -16),
                      textcoords="offset points", ha="center", va="top", fontsize=9)
        axis.annotate(f"{tbr_D[liquid_cases[1]][0]:.3f} ± {tbr_D[liquid_cases[1]][1]:.3f}",
                      (li6_percent_D[liquid_cases[1]], tbr_D[liquid_cases[1]][0]), xytext=(20, 0),
                      textcoords="offset points", ha="left", va="center", fontsize=9)
    axis.axhline(1.0, color="0.4", linestyle="--", linewidth=1, label="TBR = 1")
    axis.set_xlim(0, 44)
    axis.set_ylim(0.5, 1.4)
    axis.set(xlabel="Li-6 atoms / all Li atoms [%]", ylabel="TBR (±1σ)",
             title=f"D: blanket tritium breeding ratio\n{result_label}")
    axis.legend(frameon=False, loc="lower right")
    axis.grid(alpha=0.3)
    axis.set_axisbelow(True)
    save_figure(figure, run_directory / "D_tbr.png")

# %% [markdown]
# ### D5. Plot: where the tritium is bred *(plot)*
#
# One panel per case: FLiBe on the top row, Pb–17Li on the bottom row, natural
# lithium on the left, enriched on the right. Each coloured rectangle is one
# scored 10 cm × 20 cm bin, drawn as scored (no smoothing); its colour is that
# bin's **contribution to the total TBR**, so the bins of a panel add up to the
# TBR in its title. All four panels share one logarithmic colour scale
# (four decades below the largest bin). Bins with no score (outside the
# blanket) are left blank. The thin black line is the blanket outline from the
# y = 0 slice. Each bin's 1σ is in `D_tbr_rz.csv`.

# %%
if run_D:
    largest = 0.0
    for case_name in cases_D:
        largest = max(largest, tbr_maps_D[case_name].max())
    figure, axes = plt.subplots(2, 2, figsize=(9, 13), sharex=True, sharey=True)
    for axis, case_name in zip(axes.ravel(), cases_D):
        shown = np.ma.masked_where(tbr_maps_D[case_name] <= 0, tbr_maps_D[case_name])
        image = axis.pcolormesh(r_edges_cm, z_edges_cm, shown, cmap="viridis",
                                norm=LogNorm(vmin=largest * 1e-4, vmax=largest))
        axis.contour(pixel_r_cm, pixel_z_cm, blanket_pixels.astype(float), levels=[0.5],
                     colors="black", linewidths=0.6)
        axis.set(aspect="equal", xlim=(r_edges_cm[0], r_edges_cm[-1]), ylim=(z_edges_cm[0], z_edges_cm[-1]))
        axis.set_title(f"{cases[case_name]['label']}\nTBR = {tbr_D[case_name][0]:.3f} ± {tbr_D[case_name][1]:.3f}",
                       fontsize=10)
    for axis in axes[1]:
        axis.set_xlabel("Major radius R [cm]")
    for axis in axes[:, 0]:
        axis.set_ylabel("z [cm]")
    figure.colorbar(image, ax=axes, shrink=0.6,
                    label="Contribution to the total TBR from each R–Z bin\n(tritium per source neutron; "
                          "the bins of a panel add up to its TBR)")
    figure.suptitle(f"D: where tritium is bred (blanket only, {r_edges_cm[1] - r_edges_cm[0]:g} cm × "
                    f"{z_edges_cm[1] - z_edges_cm[0]:g} cm R–Z bins, log colour scale)\n{result_label}")
    save_figure(figure, run_directory / "D_tbr_rz_maps.png")


# %% [markdown]
# ### D6. Plot: tritium breeding along the midplane *(plot)*
#
# A radial cut through the D3 maps at the midplane. In the R–Z mesh z = 0 is a
# bin edge, so the two rows next to it (z = −20 to 0 cm and 0 to +20 cm) are
# added to make one **band from z = −20 to +20 cm**. Each point is the TBR
# contribution of one 10 cm ring of that band, plotted at the centre of its
# R bin. Going outwards: inboard blanket, then a drop to zero across the
# plasma cavity (no blanket there), then the outboard blanket.
#
# These are contributions from the 40 cm midplane band only; they do not add up
# to the whole-blanket TBR, which is in D3 and D4. No error bars: the two rows
# share the same histories, and their covariance is not saved, so the 1σ of the
# sum is not known. Each bin's own 1σ is in `D_tbr_rz.csv`.

# %%
if run_D:
    i_z_zero = int(np.argmin(np.abs(z_edges_cm)))    # index of the z = 0 edge
    if z_edges_cm[i_z_zero] != 0.0:
        raise RuntimeError("z = 0 is not an edge of the R-Z mesh, so the midplane rows cannot be paired.")
    band_low_cm = z_edges_cm[i_z_zero - 1]
    band_high_cm = z_edges_cm[i_z_zero + 1]
    r_centers_cm = (r_edges_cm[:-1] + r_edges_cm[1:]) / 2

    figure, axis = plt.subplots(figsize=(7, 4.5))
    for case_name in cases_D:
        # Row i_z_zero - 1 is just below z = 0, row i_z_zero just above it
        midplane_tbr = tbr_maps_D[case_name][i_z_zero - 1] + tbr_maps_D[case_name][i_z_zero]
        liquid = "FLiBe" if case_name in cases_D_flibe else "Pb–17Li"
        linestyle = "-" if case_name.endswith("natural") else "--"
        axis.plot(r_centers_cm, midplane_tbr, linestyle, marker=".", markersize=4, color=liquid_colors[liquid],
                  label=cases[case_name]["label"])
        print(f"{case_name:>16}: midplane band holds {midplane_tbr.sum():.4f} of the TBR {tbr_D[case_name][0]:.4f}")
    axis.set_xlim(r_edges_cm[0], r_edges_cm[-1])
    axis.set_ylim(bottom=0)
    axis.set(xlabel="Major radius R [cm]", ylabel="TBR contribution per 10 cm radial bin",
             title=f"D: midplane tritium breeding, z = {band_low_cm:g} to +{band_high_cm:g} cm\n{result_label}")
    axis.legend(fontsize=8)
    axis.grid(alpha=0.3)
    save_figure(figure, run_directory / "D_tbr_midplane.png")


# %% [markdown]
# ## Output files *(files only)*

# %%
print(f"Run folder: {run_directory}")
for path in sorted(run_directory.iterdir()):
    print(f"   {path.name}")
