# %% [markdown]
# # Part 2 on the parameterized slab: helium, damage, heating, and tritium breeding at 200 MW
#
# This notebook repeats Part 2 (`part_2.py`, the 3D DAGMC model) on the
# **parameterized extruded slab** from `../part_2_slab_comparison/`. The slab is the
# y = 0 cut of the machine (both halves, with the central bore), simplified to
# rectangles around the traced plasma and first-wall outlines, and stretched
# along y between two **mirror (reflective) faces**. Everything else matches
# the 3D notebook: materials, Li-6 enrichment, the 10 keV D–T source, nuclear
# data, photon settings, the 200 MW normalization, case names, tallies, CSV
# columns, units, and uncertainty conventions. Like the DAGMC model, the space
# inside the wall around the plasma and everything outside the magnets is void.
#
# | Section | Question | What changes | Result |
# | --- | --- | --- | --- |
# | A (2a) | Helium made in the SS316 vacuum vessel | nothing (baseline) | appm per full-power year (FPY) |
# | B (2b) | Damage to the tungsten first wall | blanket: Pb–17Li vs FLiBe | dpa per FPY |
# | C (2c) | Prompt nuclear heating of the TF magnet | TF fill: SS316 vs 50% SS316 + 50% Cu; photons on | W |
# | D (2d) | Tritium breeding ratio (TBR) | blanket liquid and its Li-6 fraction | TBR and an x–z map |
#
# **How the notebook is organised.** First comes the shared setup used by every
# section: run settings, normalization, slab geometry, materials, cases,
# source, and transport settings. Then each section has four steps:
#
# 1. **Cases and tallies**: what changed, what is counted, and the input files.
# 2. **Run**: one `openmc.run()` per case.
# 3. **Results**: read the statepoint, check it, convert to physical units, print with 1σ.
# 4. **Plot**: show the figure and save it.
#
# Headings marked *(files only)* just make folders and write files. They hold
# no physics and can be skipped when reading. Headings marked *(plot)* only
# draw figures. Slab figures are labelled "Parameterized slab" and use the same
# colours as the 3D notebook (FLiBe blue, Pb–17Li orange; TF fills grey and violet).
#
# **How to run.** Select the ZClass kernel and run all cells, or run the shared
# setup and then one section at a time. `run_A` … `run_D` switch sections on
# and off. With the saved settings the notebook copies all nine finished
# cases (A–D) from the verified slab run `part2_slab_20261203T191059371030Z`
# (2,000,000 histories per case), so no transport runs and the notebook takes
# a few minutes. With `reuse_run_name = None` all nine cases run again, about
# an hour on 8 threads. OpenMC's batch-by-batch log is hidden
# (`output=False`); errors still stop the cell. This notebook does
# not need the DAGMC statepoints; it only reads the validated CAD reports for
# colours and reference volumes.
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
# A Jupyter kernel always loads ipykernel; a plain `python part_2_slab.py` does not.
in_notebook = "ipykernel" in sys.modules
if not in_notebook:
    matplotlib.use("Agg")       # save figures without opening windows
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, to_rgb, to_rgba
from matplotlib.patches import Patch
from matplotlib.path import Path as OutlinePath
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
from tf_spectrum import plot_tf_spectra, read_tf_spectrum, slab_tf_surface_ids, tf_entry_tally, write_tf_spectra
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
# setting is 20 × 100,000 = **2,000,000 histories per case**, for all 9 cases.
#
# **How this was chosen.** The slab is built from simple surfaces, so OpenMC
# tracks it about 4× faster than the DAGMC triangle mesh. A short pilot
# (2 × 10,000 histories per case, 8 threads) measured about 4 s of start-up per
# case and these transport rates: 10,000–15,000 histories/s for the FLiBe
# cases, 2,800–4,400/s for Pb–17Li, and 6,300–6,800/s for the coupled
# neutron–photon cases in C. That adds up to about one hour for the notebook,
# the same budget as the 3D notebook (which uses 500,000 histories per case).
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
# `run_name = None` starts a new folder `outputs/part2_slab_<UTC time>/`. To add
# a section to an earlier slab run, give that folder's name instead. Cases that
# already ran there with the same settings are then reused, not run again.
#
# `reuse_run_name` copies the finished cases of `reuse_sections` (inputs and
# statepoint) from an earlier slab run folder into the new one, so they are
# not run again. A copied statepoint is used only if its batches, particles,
# seed, photon setting, and tallies (names and number of bins) match this
# notebook; `export_case` checks this. The D mesh edges of the verified run are
# the same as in D1 (x = −460 to +460 cm by 10 cm, z = −280 to +280 cm by 20 cm).

# %%
batches = 20
particles_per_batch = 100_000
threads = 8
seed = 42
ion_temperature_eV = 10_000.0     # assumed uniform plasma ion temperature [eV]
enriched_li6_percent = 30.0       # section D: Li-6 atoms as % of all Li atoms

run_A = True
run_B = True
run_C = True
run_D = True

run_name = None                   # or e.g. "part2_slab_20261203T120000000000Z"
reuse_run_name = "part2_slab_20261203T191059371030Z"   # verified 2,000,000-history slab run; None runs every case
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
# ### Slab parameters
#
# Everything is given for the **right half** as (R, z) in cm, where R is the
# distance from the centre line x = 0; the left half is the mirror image
# (x = −R). These are the `../part_2_slab_comparison/` values, measured from the CAD
# slice (the comments give the CAD values). Building order, from the plasma
# outwards:
#
# 1. **plasma** (void, neutrons born here) inside the **first-wall cavity**
#    (void gap around the plasma);
# 2. **tungsten first wall**: the cavity outline pushed outwards by
#    `first_wall_thickness_cm`;
# 3. **blanket**: a rectangle around the wall (9.70 m² per side, CAD 9.69 m²);
# 4. **vacuum vessel**: a frame of `vessel_thickness_cm` around the blanket;
# 5. **TF magnet**: one continuous rectangular frame of `tf_thickness_cm`
#    sitting directly on the vessel (the CAD has 18 separate D-shaped coils);
# 6. **CS** on the inboard face of the TF frame and **PF/EF** over the top,
#    outboard, and bottom faces. The central bore between the two CS blocks is void.
#
# Beyond the magnets there is `outside_padding_cm` of void, then a vacuum
# boundary (the DAGMC model also has 50 cm of padding, and void outside).
#
# **Extrusion depth (kept fixed).** With mirror faces in y, a neutron's path
# does not depend on the depth; the depth only sets the slab's volumes, and
# with them the atom counts used in A and B. It stays at the slab-comparison
# value, chosen so the baseline slab wall has the same volume as the DAGMC wall:
#
# $$d = \frac{V_{\mathrm{wall,\ DAGMC}}}{A_{\mathrm{wall,\ left}} + A_{\mathrm{wall,\ right}}} = 957.60\ \mathrm{cm}.$$
#
# Every slab volume is then (left area + right area) × d.

# %%
# Plasma and first-wall cavity outlines (R, z) [cm], traced from the reference slice.
plasma_outline_Rz_cm = [
    (270.7, -113.8), (261.3, -84.9), (254.7, -52.6), (252.5, -34.2), (252.5, -17.3),
    (251.4, -16.5), (251.4, 5.0), (252.5, 5.8), (253.6, 32.7), (258.0, 59.6),
    (265.7, 88.8), (273.4, 110.3), (275.0, 111.4), (294.3, 98.8), (306.3, 88.0),
    (315.1, 78.0), (327.2, 59.6), (337.1, 35.7), (340.4, 21.1), (341.5, -14.2),
    (336.0, -39.6), (323.9, -65.7), (314.0, -79.6), (302.0, -92.6), (279.4, -109.1),
]
cavity_outline_Rz_cm = [
    (323.4, -209.8), (316.8, -209.1), (309.6, -204.1), (307.4, -199.5), (307.4, -191.0),
    (309.6, -187.2), (292.1, -157.9), (282.2, -135.7), (261.9, -138.3), (240.5, -137.2),
    (240.5, 136.4), (242.1, 137.6), (267.4, 137.6), (282.2, 135.7), (297.6, 167.9),
    (309.6, 186.4), (307.4, 190.2), (308.5, 201.8), (310.7, 204.8), (317.9, 209.1),
    (325.6, 209.1), (331.6, 205.6), (336.0, 198.7), (336.0, 191.0), (330.5, 183.3),
    (325.6, 180.6), (320.6, 180.2), (307.4, 148.7), (302.0, 129.5), (323.4, 119.9),
    (344.8, 104.9), (364.5, 84.2), (377.7, 63.4), (384.3, 48.8), (389.8, 30.4),
    (393.1, 7.3), (392.0, -18.8), (388.7, -35.0), (383.2, -51.9), (372.2, -73.4),
    (359.0, -91.1), (340.4, -108.8), (321.2, -121.4), (302.0, -130.3), (309.6, -154.9),
    (320.6, -180.2), (326.7, -181.4), (330.5, -184.1), (336.0, -191.0), (334.9, -201.8),
    (330.5, -206.4),
]
plasma_scale = 1.0                 # plasma size relative to the outline, scaled about its own centre

first_wall_thickness_cm = 3.0      # tungsten; CAD 3.0 cm
blanket_inner_R_cm = 208.0         # CAD 208.0 at z = 0 (30 cm inboard blanket)
blanket_outer_R_cm = 458.1         # CAD blanket is a half-D reaching 502 cm at z = 0
blanket_bottom_z_cm = -274.8       # CAD -297.1 (bottom of the half-D)
blanket_top_z_cm = 274.1           # CAD 296.8
vessel_thickness_cm = 3.0          # CAD 3.0
tf_thickness_cm = 38.2             # CAD inboard leg 112.0–150.2; outboard 38.0; top 38.4
cs_thickness_cm = 19.3             # matches the CAD CS area (1.29 m² per side)
pf_thickness_cm = 20.4             # matches the CAD PF/EF area (2.73 m² per side)

outside_padding_cm = 50.0          # void beyond the outermost part, then a vacuum boundary
extrusion_depth_cm = 957.60        # FIXED normalization choice: V_wall(DAGMC) / baseline slab wall area

# %% [markdown]
# ### Build the slab and its volumes
#
# For each half (sign −1 = left, +1 = right):
#
# - `openmc.model.Polygon(..., basis="xz")` makes a shape in the x–z plane that
#   goes on forever in y; `-polygon` means "inside", `+polygon` "outside".
#   `cavity.offset(t)` pushes the cavity outline outwards by t.
# - Rectangles (`xz_box`) make the blanket, vessel, TF frame, CS, and PF/EF.
#   A frame is "inside the outer rectangle and not inside the inner one" (`~`).
#
# Cells are made empty here; the materials cell below fills them. One void
# cell holds the bore and everything outside the magnets.
#
# The table compares each slab volume with the validated DAGMC volume of the
# same part. The slab results in A and B are divided by the **slab's own**
# atom counts, which come from these volumes.

# %%
def xz_box(x_min, x_max, z_min, z_max):
    """Region inside an x–z rectangle. It has no ends in y; the slab faces bound it."""
    return +openmc.XPlane(x_min) & -openmc.XPlane(x_max) & +openmc.ZPlane(z_min) & -openmc.ZPlane(z_max)


def mirror_box(box_Rz, sign):
    """Turn an (R_min, R_max, z_min, z_max) box into x–z limits on the left (sign -1) or right (+1)."""
    R_min, R_max, z_min, z_max = box_Rz
    x_values = sorted([sign * R_min, sign * R_max])
    return x_values[0], x_values[1], z_min, z_max


def polygon_area(points):
    """Area of a closed polygon from its (x, z) corner points (shoelace formula) [cm²]."""
    x, z = np.asarray(points)[:, 0], np.asarray(points)[:, 1]
    return abs(np.sum(x * np.roll(z, -1) - np.roll(x, -1) * z)) / 2


def rectangle_area(box):
    return (box[1] - box[0]) * (box[3] - box[2])


# Scale the plasma about its area centre.
plasma_points = np.array(plasma_outline_Rz_cm, dtype=float)
cavity_points = np.array(cavity_outline_Rz_cm, dtype=float)
plasma_x, plasma_z = plasma_points[:, 0], plasma_points[:, 1]
cross = plasma_x * np.roll(plasma_z, -1) - np.roll(plasma_x, -1) * plasma_z
plasma_centre = np.array([np.sum((plasma_x + np.roll(plasma_x, -1)) * cross),
                          np.sum((plasma_z + np.roll(plasma_z, -1)) * cross)]) / (3 * np.sum(cross))
plasma_points = plasma_centre + plasma_scale * (plasma_points - plasma_centre)

# Layer boxes (R_min, R_max, z_min, z_max) for the right half; each layer starts where the inner one ends.
blanket_box_Rz = (blanket_inner_R_cm, blanket_outer_R_cm, blanket_bottom_z_cm, blanket_top_z_cm)
vessel_box_Rz = (blanket_inner_R_cm - vessel_thickness_cm, blanket_outer_R_cm + vessel_thickness_cm,
                 blanket_bottom_z_cm - vessel_thickness_cm, blanket_top_z_cm + vessel_thickness_cm)
tf_box_Rz = (vessel_box_Rz[0] - tf_thickness_cm, vessel_box_Rz[1] + tf_thickness_cm,
             vessel_box_Rz[2] - tf_thickness_cm, vessel_box_Rz[3] + tf_thickness_cm)
magnet_box_Rz = (tf_box_Rz[0] - cs_thickness_cm, tf_box_Rz[1] + pf_thickness_cm,
                 tf_box_Rz[2] - pf_thickness_cm, tf_box_Rz[3] + pf_thickness_cm)
cs_box_Rz = (magnet_box_Rz[0], tf_box_Rz[0], magnet_box_Rz[2], magnet_box_Rz[3])
if magnet_box_Rz[0] <= 0:
    raise RuntimeError("The CS crosses x = 0; the central bore must stay open.")

# Mirrors at the front and back of the extrusion; vacuum boundary around the void in x and z.
y_front = openmc.YPlane(-extrusion_depth_cm / 2, boundary_type="reflective")
y_back = openmc.YPlane(extrusion_depth_cm / 2, boundary_type="reflective")
outer_x_cm = magnet_box_Rz[1] + outside_padding_cm
lowest_z_cm = magnet_box_Rz[2] - outside_padding_cm
highest_z_cm = magnet_box_Rz[3] + outside_padding_cm
inside_slab = +y_front & -y_back
inside_boundary = (inside_slab & +openmc.XPlane(-outer_x_cm, boundary_type="vacuum")
                   & -openmc.XPlane(outer_x_cm, boundary_type="vacuum")
                   & +openmc.ZPlane(lowest_z_cm, boundary_type="vacuum")
                   & -openmc.ZPlane(highest_z_cm, boundary_type="vacuum"))

slab_parts = {}          # slab_parts[side][part] = cell
slab_area_cm2 = {}       # slab_area_cm2[side][part] = cross-section area [cm²]
slab_outlines = {}       # x–z corner points of the plasma, for plots
wall_outer_outlines = {} # x–z corner points of the outer first-wall surface (inner edge of the blanket), for plots
outside_region = inside_boundary
for side, sign in (("left", -1), ("right", 1)):
    plasma_polygon = openmc.model.Polygon(plasma_points * [sign, 1], basis="xz")
    cavity_polygon = openmc.model.Polygon(cavity_points * [sign, 1], basis="xz")
    wall_outer_polygon = cavity_polygon.offset(first_wall_thickness_cm)
    blanket_box = mirror_box(blanket_box_Rz, sign)
    vessel_box = mirror_box(vessel_box_Rz, sign)
    tf_box = mirror_box(tf_box_Rz, sign)
    cs_box = mirror_box(cs_box_Rz, sign)
    magnet_box = mirror_box(magnet_box_Rz, sign)

    slab_parts[side] = {
        "plasma": openmc.Cell(name=f"plasma_{side}", region=-plasma_polygon & inside_slab),
        "gap": openmc.Cell(name=f"inner_gap_{side}", region=-cavity_polygon & +plasma_polygon & inside_slab),
        "first_wall": openmc.Cell(name=f"first_wall_{side}",
                                  region=-wall_outer_polygon & +cavity_polygon & inside_slab),
        "blanket": openmc.Cell(name=f"blanket_{side}", region=xz_box(*blanket_box) & +wall_outer_polygon & inside_slab),
        "vessel": openmc.Cell(name=f"vessel_{side}", region=xz_box(*vessel_box) & ~xz_box(*blanket_box) & inside_slab),
        "tf": openmc.Cell(name=f"tf_frame_{side}", region=xz_box(*tf_box) & ~xz_box(*vessel_box) & inside_slab),
        "cs": openmc.Cell(name=f"cs_{side}", region=xz_box(*cs_box) & inside_slab),
        "pf": openmc.Cell(name=f"pf_ef_{side}",
                          region=xz_box(*magnet_box) & ~xz_box(*tf_box) & ~xz_box(*cs_box) & inside_slab),
    }
    outside_region = outside_region & ~xz_box(*magnet_box)

    plasma_area = polygon_area(plasma_polygon.points)
    cavity_area = polygon_area(cavity_polygon.points)
    wall_outer_area = polygon_area(wall_outer_polygon.points)
    slab_area_cm2[side] = {
        "plasma": plasma_area, "first_wall": wall_outer_area - cavity_area,
        "blanket": rectangle_area(blanket_box) - wall_outer_area,
        "vessel": rectangle_area(vessel_box) - rectangle_area(blanket_box),
        "tf": rectangle_area(tf_box) - rectangle_area(vessel_box),
        "cs": rectangle_area(cs_box),
        "pf": rectangle_area(magnet_box) - rectangle_area(tf_box) - rectangle_area(cs_box),
    }
    slab_outlines[side] = plasma_polygon.points
    wall_outer_outlines[side] = wall_outer_polygon.points

    # Shape checks: the plasma sits inside the cavity, and the wall inside the blanket rectangle.
    if not OutlinePath(cavity_polygon.points).contains_points(plasma_polygon.points).all():
        raise RuntimeError(f"{side}: the plasma pokes out of the first-wall cavity.")
    wall_x, wall_z = wall_outer_polygon.points[:, 0], wall_outer_polygon.points[:, 1]
    if not (blanket_box[0] < wall_x.min() and wall_x.max() < blanket_box[1]
            and blanket_box[2] < wall_z.min() and wall_z.max() < blanket_box[3]):
        raise RuntimeError(f"{side}: the first wall pokes out of the blanket rectangle.")

outside_cell = openmc.Cell(name="void_outside_and_bore", region=outside_region)
slab_cells = [outside_cell]
for side in ("left", "right"):
    slab_cells.extend(slab_parts[side].values())
slab_geometry = openmc.Geometry(openmc.Universe(cells=slab_cells))
plasma_cells = [slab_parts["left"]["plasma"], slab_parts["right"]["plasma"]]

# Slab volumes (both halves), keyed by the same tags as the DAGMC model.
part_for_tag = {"Vacuum": "plasma", "first_wall": "first_wall", "shielding": "blanket",
                "vacuum_vessel": "vessel", "tf_coils": "tf", "cs_magnet": "cs", "pf_coils": "pf"}
volume_cm3 = {}
for tag, part in part_for_tag.items():
    volume_cm3[tag] = (slab_area_cm2["left"][part] + slab_area_cm2["right"][part]) * extrusion_depth_cm

# Validated DAGMC volumes, for reference only (read from the geometry report, not from any statepoint).
config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
cross_sections = nuclear_data_path(config)      # ENDF/B-VIII.1 copy in OPENMC/data/
openmc.config["cross_sections"] = cross_sections  # add_element() and openmc.run() use this copy
dagmc_volume_cm3 = {}
for volume in validation["volume_mesh_checks"]:
    dagmc_volume_cm3[volume["material"]] = dagmc_volume_cm3.get(volume["material"], 0.0) + volume["signed_volume_cm3"]

print(f"{'tag':>14} {'slab area per side [m²]':>23} {'slab volume [m³]':>17} {'DAGMC volume [m³]':>18} {'slab/DAGMC':>11}")
for tag, part in part_for_tag.items():
    print(f"{tag:>14} {slab_area_cm2['right'][part] / 1e4:23.3f} {volume_cm3[tag] / 1e6:17.3f} "
          f"{dagmc_volume_cm3[tag] / 1e6:18.3f} {volume_cm3[tag] / dagmc_volume_cm3[tag]:11.3f}")
print(f"Extrusion depth {extrusion_depth_cm} cm (fixed); mirrors at y = ±{extrusion_depth_cm / 2:.2f} cm; "
      f"bore x = ±{magnet_box_Rz[0]:.1f} cm; vacuum boundary at x = ±{outer_x_cm:.1f} cm, "
      f"z = {lowest_z_cm:.1f} to {highest_z_cm:.1f} cm")


# %% [markdown]
# ## Materials
#
# The same recipes as the 3D notebook (`part_2.py`), where the sources are
# discussed. Each region gets one **bulk fill**:
#
# | Region | Bulk fill | Source |
# | --- | --- | --- |
# | First wall | Tungsten, 19.3 g/cm³ | Assignment 2b |
# | Blanket | FLiBe (Li₂BeF₄) with natural Li as the baseline; Pb–17Li in B and D; enriched Li in D; 900 K | ARC's FLiBe blanket (Sorbom et al. 2015; Kuang et al. 2018); Pb–17Li from the assignment |
# | Vacuum vessel | SS316, 8.00 g/cm³ (PNNL-15870 Rev. 2) | Assignment 2a |
# | TF magnet | 100% SS316, or 50% SS316 + 50% Cu by volume in C | Assignment 2c |
# | CS and PF | 50% SS316 + 50% Cu by volume, the same in every case | Stand-in for the ARC/SPARC REBCO coils (Sorbom et al. 2015; Creely et al. 2020) |
#
# FLiBe density 2413 − 0.488 T kg/m³ (Janz; Romatoski & Hu 2017); Pb–17Li
# density 10520.35 − 1.19051 T kg/m³ (Mas de les Valls et al. 2008). The
# enriched liquids keep the natural liquid's atoms per cm³. The liquids use
# 900 K data and FLiBe uses the Li/Be/F thermal-scattering tables.
#
# At the end of the cell the slab cells get their fills. The first wall,
# vessel, CS, and PF never change; the blanket and TF fills shown here are the
# baseline, and each case sets them again before it is exported.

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

# Fill the slab cells (plasma, gap, bore, and outside stay void, as in the DAGMC model).
for side in ("left", "right"):
    slab_parts[side]["first_wall"].fill = tungsten
    slab_parts[side]["blanket"].fill = flibe_natural      # baseline; each case sets it again
    slab_parts[side]["vessel"].fill = vessel
    slab_parts[side]["tf"].fill = tf_ss316                # baseline; each case sets it again
    slab_parts[side]["cs"].fill = cs_magnet
    slab_parts[side]["pf"].fill = pf_magnet


# %% [markdown]
# ## Named cases
#
# The same cases and names as the 3D notebook. A **case** is one set of
# materials that gets its own OpenMC run; its inputs and statepoint go in
# `outputs/part2_slab_<run>/cases/<case_name>/`. Section C also turns on
# photon transport for its cases.
#
# | Case | Blanket | Li-6 in Li | TF fill |
# | --- | --- | --- | --- |
# | `A_flibe_natural` | FLiBe | natural (7.59%) | SS316 |
# | `B_pbli_natural`, `B_flibe_natural` | Pb–17Li, FLiBe | natural | SS316 |
# | `C_tf_ss316`, `C_tf_ss316_cu` | FLiBe | natural | SS316, or 50% SS316 + 50% Cu |
# | `D_flibe_natural`, `D_flibe_li30` | FLiBe | natural, 30% | SS316 |
# | `D_pbli_natural`, `D_pbli_li30` | Pb–17Li | natural, 30% | SS316 |
#
# Each case also has a short `label` that the plots use instead of the case name.
#
# **Plot colours.** The same as the 3D notebook: every figure uses the same
# colour for each blanket liquid (FLiBe blue, Pb–17Li orange) and for each TF
# fill (100% SS316 grey, 50/50 SS316 + Cu violet). Pb–17Li bars and the
# Cu-filled TF bars are also hatched, so the figures still read in black and
# white. The exact values ± 1σ are printed in each results cell.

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

# Plot colours (light fill + coloured outline) and hatching, the same in every figure and in part_2.py
liquid_colors = {"FLiBe": "#257de0", "Pb–17Li": "#f47230"}
liquid_hatches = {"FLiBe": "", "Pb–17Li": "//"}
tf_colors = {"C_tf_ss316": "#666666", "C_tf_ss316_cu": "#6a4ce2"}
tf_hatches = {"C_tf_ss316": "", "C_tf_ss316_cu": "\\\\"}
steel_color = "#666666"                                     # SS316 vessel in A
error_bar_style = {"ecolor": "black", "elinewidth": 1.3, "capthick": 1.3}


# %% [markdown]
# ## Source (same distributions as the 3D notebook)
#
# Isotropic neutrons with OpenMC's thermal D–T spectrum at 10 keV
# (`reactants="DT"`), weight 1. Births are **uniform in volume over both slab
# plasmas together**: OpenMC picks random points in one box that covers both
# plasma halves (through the full depth) and keeps only points inside either
# plasma cell. Each half therefore gets births in proportion to its volume,
# and the total is one source neutron per history.

# %%
plasma_R_max = plasma_points[:, 0].max()
space = openmc.stats.Box((-plasma_R_max, -extrusion_depth_cm / 2, plasma_points[:, 1].min()),
                         (plasma_R_max, extrusion_depth_cm / 2, plasma_points[:, 1].max()))
source_energy = openmc.stats.fusion_neutron_spectrum(ion_temp=ion_temperature_eV, reactants="DT")
source = openmc.IndependentSource(
    space=space, angle=openmc.stats.Isotropic(), energy=source_energy,
    constraints={"domains": plasma_cells, "rejection_strategy": "resample"},
)
source.strength = 1.0
print(f"Birth spectrum: mean {source_energy.mean_value / 1e6:.4f} MeV, std dev {source_energy.std_dev / 1e6:.4f} MeV")
print(f"Source box: x ±{plasma_R_max:.1f} cm, full depth in y, z {plasma_points[:, 1].min():.1f} to "
      f"{plasma_points[:, 1].max():.1f} cm")


# %% [markdown]
# ## Transport settings (shared by every section)
#
# The same settings as the 3D notebook. Photon transport is off here; section
# C switches it on for its own cases. The tallies are defined in each section.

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
# Makes `outputs/part2_slab_<run>/`, writes `run_settings.json` (with the slab
# parameters and volumes), and saves a copy of this script there. With
# `reuse_run_name` set, it first copies the finished cases of `reuse_sections`
# from that slab run into `cases/`.
#
# `export_case` writes one case's XML inputs to `cases/<case_name>/`, reuses a
# statepoint already made there with the same settings and the same tallies
# (names and number of bins), and refuses to overwrite one made with other
# settings.

# %%
if run_name is None:
    run_name = "part2_slab_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
run_directory = STUDY_DIRECTORY / "outputs" / run_name
run_directory.mkdir(parents=True, exist_ok=True)

# Copy finished cases (inputs, summary, statepoint) from the earlier slab run; export_case checks them later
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
    "geometry": "parameterized extruded slab (both halves, reflective y faces, void outside)",
    "openmc_version": openmc.__version__, "cross_sections": cross_sections,
    "batches": batches, "particles_per_batch": particles_per_batch, "threads": threads, "seed": seed,
    "result_label": result_label, "sections_on": {"A": run_A, "B": run_B, "C": run_C, "D": run_D},
    "reuse_run_name": reuse_run_name, "reuse_sections": reuse_sections, "copied_cases": reused_cases,
    "ion_temperature_eV": ion_temperature_eV, "fusion_power_MW": fusion_power_MW,
    "energy_per_reaction_MeV": energy_per_reaction_MeV, "neutrons_per_second": neutrons_per_second,
    "enriched_li6_percent": enriched_li6_percent,
    "slab_parameters": {
        "plasma_scale": plasma_scale, "first_wall_thickness_cm": first_wall_thickness_cm,
        "blanket_box_Rz_cm": blanket_box_Rz, "vessel_box_Rz_cm": vessel_box_Rz, "tf_box_Rz_cm": tf_box_Rz,
        "cs_box_Rz_cm": cs_box_Rz, "magnet_box_Rz_cm": magnet_box_Rz, "outside_padding_cm": outside_padding_cm,
        "extrusion_depth_cm": extrusion_depth_cm,
        "plasma_outline_Rz_cm": plasma_outline_Rz_cm, "cavity_outline_Rz_cm": cavity_outline_Rz_cm},
    "slab_area_per_side_cm2": slab_area_cm2["right"], "volumes_cm3": volume_cm3,
    "dagmc_volumes_cm3_reference": dagmc_volume_cm3,
    "materials": "same recipes as part_2.py (W wall; FLiBe or Pb-17Li at 900 K; SS316 vessel; "
                 "SS316 or 50/50 SS316+Cu TF; 50/50 SS316+Cu CS and PF)",
    "cases": case_descriptions,
}
write_json(run_directory / "run_settings.json", run_settings)
shutil.copy2(STUDY_DIRECTORY / "part_2_slab.py", run_directory / "part_2_slab.py")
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
    openmc.Model(slab_geometry, materials, settings, openmc.Tallies([*tallies, *new_run_tallies])).export_to_xml(case_directory)
    print(f"   inputs written to {case_directory}")


# %% [markdown]
# ## Slab geometry *(plot)*
#
# OpenMC's own slice of the slab at y = 0, coloured by material, with the
# plasma drawn in cyan. White is void. `plot_slab` is reused for the
# section D bin check.

# %%
color_for_tag = {component["tag"]: component["color"] for component in config["components"]}
# OpenMC's plot wants colours as (R, G, B) from 0 to 255.
rgb_for_tag = {}
for tag, color in color_for_tag.items():
    red, green, blue = to_rgb(color)
    rgb_for_tag[tag] = (int(255 * red), int(255 * green), int(255 * blue))
material_colors = {tungsten: rgb_for_tag["first_wall"], vessel: rgb_for_tag["vacuum_vessel"],
                   cs_magnet: rgb_for_tag["cs_magnet"], pf_magnet: rgb_for_tag["pf_coils"],
                   tf_ss316: rgb_for_tag["tf_coils"], tf_ss316_cu: rgb_for_tag["tf_coils"]}
for liquid in (flibe_natural, flibe_enriched, pbli_natural, pbli_enriched):
    material_colors[liquid] = rgb_for_tag["shielding"]
fill_labels = {
    "Vacuum": "Plasma (void; neutrons born here)",
    "first_wall": "First wall: tungsten",
    "shielding": "Blanket: FLiBe or Pb–17Li (by case)",
    "vacuum_vessel": "Vacuum vessel: SS316",
    "tf_coils": "TF frame: SS316 or 50/50 SS316+Cu (by case)",
    "cs_magnet": "CS: 50/50 SS316+Cu (fixed)",
    "pf_coils": "PF/EF: 50/50 SS316+Cu (fixed)",
}


def plot_slab(axis):
    """Draw OpenMC's y = 0 slice of the slab on an axis, with the plasma in cyan."""
    # OpenMC loads the materials' data to make the plot, so it needs the temperature settings too.
    plot_model = openmc.Model(geometry=slab_geometry, settings=settings)
    plot_model.plot(origin=(0.0, 0.0, (lowest_z_cm + highest_z_cm) / 2),
                    width=(2 * outer_x_cm, highest_z_cm - lowest_z_cm), pixels=(1200, 900),
                    basis="xz", color_by="material", colors=material_colors, axes=axis)
    for side in ("left", "right"):
        axis.fill(slab_outlines[side][:, 0], slab_outlines[side][:, 1], color=color_for_tag["Vacuum"])


figure, axis = plt.subplots(figsize=(12, 8))
plot_slab(axis)
axis.set(xlabel="x [cm]", ylabel="z [cm]",
         title=f"Parameterized slab at y = 0 (extruded {extrusion_depth_cm} cm in y between mirror faces)")
handles = []
for tag, label in fill_labels.items():
    handles.append(Patch(color=color_for_tag[tag], label=label))
handles.append(Patch(facecolor="white", edgecolor="0.6", label="Void"))
axis.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=3, frameon=False, fontsize=9)
save_figure(figure, run_directory / "geometry_slice.png")


# %% [markdown]
# ## A — Helium in the SS316 vacuum vessel (2a)
#
# **What changed:** nothing; this is the baseline. FLiBe blanket with natural
# lithium, SS316 vessel, 100% SS316 TF fill, neutrons only.
#
# Fast neutrons knock alpha particles out of the steel nuclei (mostly Ni, Fe,
# Cr). Each alpha stops and becomes a helium atom. Over one full-power year, in
# atomic parts per million of the whole vessel:
#
# $$\mathrm{He\ [appm]} = \frac{(\mathrm{He\ atoms\ per\ source\ neutron})\times N_{\mathrm{FPY}}}
#   {N_{\mathrm{vessel\ atoms}}}\times10^{6},\qquad N_{\mathrm{FPY}} = S\times(365\times86400\ \mathrm{s}),$$
#
# with $N_{\mathrm{vessel\ atoms}}$ = SS316 atoms per cm³ × the **slab** vessel
# volume (both halves × extrusion depth).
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
        for side in ("left", "right"):
            slab_parts[side]["blanket"].fill = case["blanket"]
            slab_parts[side]["tf"].fill = case["tf_magnet"]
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

    # Atoms in the slab vessel = (atoms per barn-cm) × 1e24 × slab vessel volume [cm³]
    vessel_atoms = sum(vessel.get_nuclide_atom_densities().values()) * 1e24 * volume_cm3["vacuum_vessel"]
    neutrons_per_FPY = neutrons_per_second * 365 * 24 * 3600
    appm_per_FPY = neutrons_per_FPY / vessel_atoms * 1e6        # per source neutron -> appm per FPY
    helium_A = {
        "He-4": (he4_per_source * appm_per_FPY, he4_std * appm_per_FPY),
        "He-3": (he3_per_source * appm_per_FPY, he3_std * appm_per_FPY),
        "total": ((he4_per_source + he3_per_source) * appm_per_FPY, (he4_std + he3_std) * appm_per_FPY),
    }
    print(f"{result_label}: {cases[case_name]['description']}")
    print(f"Slab SS316 vessel: {volume_cm3['vacuum_vessel'] / 1e6:.3f} m³, {vessel_atoms:.4e} atoms; "
          f"{neutrons_per_FPY:.4e} source neutrons per FPY")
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
             title=f"A: helium in the SS316 vessel, slab (±1σ)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    save_figure(figure, run_directory / "A_vessel_helium.png")


# %% [markdown]
# ## B — Damage to the tungsten first wall (2b)
#
# **What changed from A:** the blanket liquid. Pb–17Li and FLiBe, both with
# natural lithium; the same tungsten wall, SS316 vessel, and 100% SS316 TF fill.
#
# The NRT model turns the recoil energy that goes into moving tungsten atoms
# (the **damage energy**) into displacements, with $E_d$ = 90 eV (ASTM E521):
#
# $$\mathrm{dpa} = \frac{(\mathrm{damage\ eV\ per\ source\ neutron})\times\dfrac{0.8}{2E_d}\times N_{\mathrm{FPY}}}
#   {N_{\mathrm{W\ atoms}}},$$
#
# with $N_{\mathrm{W\ atoms}}$ from the **slab** wall volume (both halves).
# This is an average over both 3 cm slab walls.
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
        for side in ("left", "right"):
            slab_parts[side]["blanket"].fill = case["blanket"]
            slab_parts[side]["tf"].fill = case["tf_magnet"]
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
    print(f"Slab tungsten first wall: {volume_cm3['first_wall'] / 1e6:.3f} m³, {tungsten_atoms:.4e} atoms")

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
# One bar per blanket, with each case's own 1σ cap. The 1σ is a small fraction
# of the value, so the two cap lines of each error bar can sit on top of each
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
             title=f"B: tungsten first wall, Parameterized slab, 200 MW, 1 FPY (±1σ per case)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
    save_figure(figure, run_directory / "B_first_wall_dpa.png")


# %% [markdown]
# ## C — Prompt nuclear heating of the TF magnet (2c)
#
# **What changed from A:** the TF fill, and photons are now transported. The
# blanket stays FLiBe with natural lithium. The TF frame is either 100% SS316
# or a uniform 50% SS316 + 50% copper mix by volume (8.48 g/cm³).
#
# Neutrons heat the magnet through recoiling nuclei and charged particles from
# reactions; gamma rays heat it through the electrons (and electron–positron
# pairs) they set moving.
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
# **The TF is the biggest geometric approximation in the slab.** The CAD has
# 18 separate D-shaped coils with void between them and the vessel; the slab
# has one continuous rectangular frame sitting on the vessel, extruded through
# the whole depth. So the slab TF holds a different mass of steel and sees the
# vessel more directly. The results cell prints and saves the slab TF mass next
# to the mass of the DAGMC coils with the same fill.
#
# ### C1. Cases and tallies
#
# Coupled neutron–photon transport is switched on for these cases. The two heating tallies
# on each case's TF fill use the **analog** estimator, because the photon
# files in this library have no heating numbers:
#
# - `tf_heating`: all heat deposited in the TF frame (eV per source neutron);
# - `tf_heating_by_particle`: the same heat split by the particle bin it is
#   booked under (neutron, photon, electron, positron).
# - `tf_neutron_entry_spectrum`: neutron crossings into the TF material by
#   energy. This diagnostic is included in new C runs.

# %%
cases_C = ["C_tf_ss316", "C_tf_ss316_cu"]

settings.photon_transport = True
if run_C:
    tf_cell_ids = {slab_parts[side]["tf"].id for side in ("left", "right")}
    tf_surface_ids = slab_tf_surface_ids(slab_geometry)
    outside_tf_cells = [cell.id for cell in slab_cells if cell.id not in tf_cell_ids]
    for case_name in cases_C:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        for side in ("left", "right"):
            slab_parts[side]["blanket"].fill = case["blanket"]
            slab_parts[side]["tf"].fill = case["tf_magnet"]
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
# The total has its own tally and 1σ. The TF masses (no uncertainty) are saved
# in the same table.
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
    tf_mass_kg_C = {}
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
        # TF mass = fill density [g/cm³] × volume [cm³] / 1000, for the slab frame and for the DAGMC coils
        density_g_cm3 = cases[case_name]["tf_magnet"].get_mass_density()
        tf_mass_kg_C[case_name] = {"slab frame": density_g_cm3 * volume_cm3["tf_coils"] / 1000,
                                   "DAGMC coils (reference)": density_g_cm3 * dagmc_volume_cm3["tf_coils"] / 1000}

        print(f"{case_name}: {cases[case_name]['description']}")
        print(f"   checks: photon transport on; filter = material {total_material_ids[0]} '{filter_material.name}' "
              f"({filter_material.get_mass_density():.2f} g/cm³, Cu: {filter_has_cu}); "
              f"particle bins - total = {split_difference:.1e} (relative)")
        for particle, (value, sigma) in bins_W_C[case_name].items():
            print(f"   {particle + ' bin':>15}: {value:.4g} ± {sigma:.2g} W")
        for part, (value, sigma) in heating_C[case_name].items():
            print(f"   {part:>15}: {value:.4g} ± {sigma:.2g} W (1σ)")
        print(f"   TF mass: slab frame {tf_mass_kg_C[case_name]['slab frame'] / 1000:.1f} t "
              f"({volume_cm3['tf_coils'] / 1e6:.1f} m³); DAGMC coils with the same fill "
              f"{tf_mass_kg_C[case_name]['DAGMC coils (reference)'] / 1000:.1f} t "
              f"({dagmc_volume_cm3['tf_coils'] / 1e6:.1f} m³)")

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
            for where, mass_kg in tf_mass_kg_C[case_name].items():
                writer.writerow([case_name, cases[case_name]["description"], f"TF mass, {where}",
                                 mass_kg, 0.0, "kg", histories_per_case, result_label])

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
    axis.set_ylim(0, 1.25 * max(heating_C["C_tf_ss316"]["total"][0], heating_C["C_tf_ss316_cu"]["total"][0]) / 1e6)
    axis.set(ylabel="Prompt TF heating, total [MW]",
             title=f"C: TF nuclear heating, Parameterized slab, 200 MW, FLiBe blanket (±1σ per case)\n{result_label}")
    axis.grid(axis="y", alpha=0.3)
    axis.set_axisbelow(True)
    save_figure(figure, run_directory / "C_tf_heating.png")

# %% [markdown]
# ### C5. Plot: neutron and photon-related parts *(plot)*
#
# Neutron heat and photon-related heat for the two TF fills, in MW with 1σ
# error bars. The two parts can differ by more than a factor of ten, so the
# axis is logarithmic.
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
    axis.set(ylabel="TF heating [MW]", title=f"C: TF heating by particle type, slab (±1σ)\n{result_label}")
    axis.legend(fontsize=8)
    axis.grid(axis="y", alpha=0.3)
    save_figure(figure, run_directory / "C_tf_heating_components.png")


# %% [markdown]
# ### C6. Plot: neutron energies entering the TF frame *(plot)*
#
# The partial current counts neutron entries into the frame across both slab
# halves. Reflections at a mirror face within the TF frame are excluded by
# the outside-cell filter. A neutron that exits and comes back counts again.
# The plot gives entries per source neutron per decade of energy. The shaded
# 1–100 keV band is useful for comparing with copper capture data.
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
        figure = plot_tf_spectra(tf_spectra, f"Slab model, {result_label}")
        save_figure(figure, run_directory / "C_tf_neutron_spectrum.png")


# %% [markdown]
# ## D — Tritium breeding ratio (2d)
#
# **What changed from A:** the whole blanket region is filled with one liquid at
# a time, Pb–17Li or FLiBe, each with natural lithium and with
# `enriched_li6_percent` Li-6. The TF fill stays SS316.
#
# Tritium is bred by Li-6 + n → T + He-4 (best with slow neutrons) and
# Li-7 + n → T + He-4 + n′ (needs fast neutrons). Every D–T reaction burns one
# tritium and makes one source neutron, so **tritium made per source neutron
# is the TBR**; no conversion is needed.
#
# ### D1. Cases and tallies
#
# Two tallies on each case's blanket liquid, neutrons only, scoring
# `H3-production` (tritium atoms per source neutron):
#
# - `blanket_tbr`: the whole blanket (both halves), which is the TBR;
# - `blanket_tbr_xz`: the same, split into x–z bins, **10 cm in x by 20 cm
#   in z**, each running through the full depth in y. Each bin's value is its
#   **contribution to the total TBR**, so the bins add up to the TBR.
#
# **Mesh bounds.** The slab blankets are the rectangles |x| = 208.0–458.1 cm,
# z = −274.8 to +274.1 cm (from the slab parameters). The mesh, x = −460 to
# +460 cm and z = −280 to +280 cm (92 × 28 bins), covers them; the cell stops
# if it does not. The definitive check comes in D3: if any blanket were
# outside the mesh, the bins would add up to less than the whole-blanket TBR.

# %%
cases_D_flibe = ["D_flibe_natural", f"D_flibe_{enriched_name}"]
cases_D_pbli = ["D_pbli_natural", f"D_pbli_{enriched_name}"]
cases_D = cases_D_flibe + cases_D_pbli

x_edges_cm = np.arange(-460.0, 461.0, 10.0)     # 10 cm in x: -460 to +460 cm, 92 bins
z_edges_cm = np.arange(-280.0, 281.0, 20.0)     # 20 cm in z: -280 to +280 cm, 28 bins
print(f"Slab blankets: |x| = {blanket_box_Rz[0]:.1f}–{blanket_box_Rz[1]:.1f} cm, "
      f"z = {blanket_box_Rz[2]:.1f} to {blanket_box_Rz[3]:.1f} cm")
print(f"x–z mesh: x = {x_edges_cm[0]:g} to {x_edges_cm[-1]:g} cm in {len(x_edges_cm) - 1} bins of "
      f"{x_edges_cm[1] - x_edges_cm[0]:g} cm; z = {z_edges_cm[0]:g} to {z_edges_cm[-1]:g} cm in "
      f"{len(z_edges_cm) - 1} bins of {z_edges_cm[1] - z_edges_cm[0]:g} cm")
if (x_edges_cm[0] > -blanket_box_Rz[1] or x_edges_cm[-1] < blanket_box_Rz[1]
        or z_edges_cm[0] > blanket_box_Rz[2] or z_edges_cm[-1] < blanket_box_Rz[3]):
    raise RuntimeError("The x-z mesh does not cover the whole blanket; widen x_edges_cm or z_edges_cm.")
xz_mesh = openmc.RectilinearMesh(name="blanket x-z bins")
xz_mesh.x_grid = x_edges_cm
xz_mesh.y_grid = [-extrusion_depth_cm / 2, extrusion_depth_cm / 2]
xz_mesh.z_grid = z_edges_cm

settings.photon_transport = False
if run_D:
    for case_name in cases_D:
        case = cases[case_name]
        print(f"{case_name}: {case['description']}")
        for side in ("left", "right"):
            slab_parts[side]["blanket"].fill = case["blanket"]
            slab_parts[side]["tf"].fill = case["tf_magnet"]
        blanket_filter = openmc.MaterialFilter([case["blanket"]])
        neutrons = openmc.ParticleFilter(["neutron"])
        blanket_tbr = openmc.Tally(name="blanket_tbr")
        blanket_tbr.filters = [blanket_filter, neutrons]
        blanket_tbr.scores = ["H3-production"]
        blanket_tbr_xz = openmc.Tally(name="blanket_tbr_xz")
        blanket_tbr_xz.filters = [blanket_filter, openmc.MeshFilter(xz_mesh), neutrons]
        blanket_tbr_xz.scores = ["H3-production"]
        materials = openmc.Materials([tungsten, case["blanket"], vessel, case["tf_magnet"], cs_magnet, pf_magnet])
        export_case(case_name, materials, [blanket_tbr, blanket_tbr_xz])
else:
    print("Section D is off (run_D = False): its run, results, and plot cells do nothing.")

# %% [markdown]
# ### D1b. Check the x–z bins *(plot)*
#
# The bin grid drawn over the slab slice. The material filter keeps only
# scores inside the blanket, so bins over the gap, wall, vessel, or bore stay empty.

# %%
if run_D:
    figure, axis = plt.subplots(figsize=(12, 8))
    plot_slab(axis)
    axis.vlines(x_edges_cm, z_edges_cm[0], z_edges_cm[-1], color="black", linewidth=0.3)
    axis.hlines(z_edges_cm, x_edges_cm[0], x_edges_cm[-1], color="black", linewidth=0.3)
    axis.set(xlabel="x [cm]", ylabel="z [cm]",
             title=f"D: {x_edges_cm[1] - x_edges_cm[0]:g} cm × {z_edges_cm[1] - z_edges_cm[0]:g} cm "
                   "x–z tally bins over the Parameterized slab (y = 0 cut)")
    save_figure(figure, run_directory / "D_xz_bins.png")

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
# The mesh bins are ordered with x changing fastest (there is one y bin), so
# each map is reshaped to (z bins, x bins). Each bin keeps its own 1σ from the
# statepoint.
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
# and its 1σ) to `D_tbr_xz.csv`, and the check to `D_checks.csv`.

# %%
if run_D:
    n_x = len(x_edges_cm) - 1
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
            xz_bins = statepoint.get_tally(name="blanket_tbr_xz")
            tbr_maps_D[case_name] = xz_bins.mean.ravel().reshape(n_z, n_x)
            tbr_map_std_D[case_name] = xz_bins.std_dev.ravel().reshape(n_z, n_x)
        densities = cases[case_name]["blanket"].get_nuclide_atom_densities()
        li6_percent_D[case_name] = 100 * densities["Li6"] / (densities["Li6"] + densities["Li7"])

        # Check: the x-z bins add up to the whole-blanket TBR
        bin_sum = tbr_maps_D[case_name].sum()
        sum_difference = abs(bin_sum - tbr_D[case_name][0]) / tbr_D[case_name][0]
        if sum_difference > 1e-9:
            raise RuntimeError(f"{case_name}: the x-z bins add up to {bin_sum:.6f}, not the TBR "
                               f"{tbr_D[case_name][0]:.6f}. Part of the blanket is outside the mesh.")
        checks_D.append({"case": case_name, "integrated_tbr": tbr_D[case_name][0],
                         "integrated_tbr_std_dev": tbr_D[case_name][1], "xz_bin_sum": bin_sum,
                         "relative_difference": sum_difference, "x_min_cm": x_edges_cm[0], "x_max_cm": x_edges_cm[-1],
                         "dx_cm": x_edges_cm[1] - x_edges_cm[0], "z_min_cm": z_edges_cm[0],
                         "z_max_cm": z_edges_cm[-1], "dz_cm": z_edges_cm[1] - z_edges_cm[0],
                         "bins_with_score": int((tbr_maps_D[case_name] > 0).sum())})
        print(f"{case_name:>16}: TBR {tbr_D[case_name][0]:.4f} ± {tbr_D[case_name][1]:.2g} (1σ); "
              f"x–z bins add up to {bin_sum:.4f} (relative difference {sum_difference:.1e}); "
              f"largest bin {tbr_maps_D[case_name].max():.3g}")
    print(result_label)

    # Save the numbers (files only)
    with (run_directory / "D_results.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "description", "quantity", "value", "std_dev", "unit", "histories", "label"])
        for case_name in cases_D:
            writer.writerow([case_name, cases[case_name]["description"], "TBR", tbr_D[case_name][0],
                             tbr_D[case_name][1], "tritium per source neutron", histories_per_case, result_label])
    with (run_directory / "D_tbr_xz.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "x_low_cm", "x_high_cm", "z_low_cm", "z_high_cm", "tbr_contribution",
                         "tbr_contribution_std_dev"])
        for case_name in cases_D:
            for i_z in range(n_z):
                for i_x in range(n_x):
                    writer.writerow([case_name, x_edges_cm[i_x], x_edges_cm[i_x + 1], z_edges_cm[i_z],
                                     z_edges_cm[i_z + 1], tbr_maps_D[case_name][i_z, i_x],
                                     tbr_map_std_D[case_name][i_z, i_x]])
    with (run_directory / "D_checks.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(checks_D[0]))
        writer.writeheader()
        for row in checks_D:
            writer.writerow(row)

# %% [markdown]
# ### D4. Plot: TBR against the Li-6 fraction *(plot)*
#
# Hollow markers with 1σ caps (circles FLiBe, squares Pb–17Li). Each point's
# value ± 1σ is written beside it. The dashed line is TBR = 1.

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
    axis.set(xlabel="Li-6 atoms / all Li atoms [%]", ylabel="TBR (±1σ)",
             title=f"D: blanket tritium breeding ratio, Parameterized slab\n{result_label}")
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
# TBR in its title. All four panels share one logarithmic colour scale (four
# decades below the largest bin). Bins with no score (outside the blanket) are
# left blank. The thin black lines outline each blanket: its outer rectangle
# and the first wall it wraps around. Each bin's 1σ is in `D_tbr_xz.csv`.

# %%
if run_D:
    largest = 0.0
    for case_name in cases_D:
        largest = max(largest, tbr_maps_D[case_name].max())
    figure, axes = plt.subplots(2, 2, figsize=(15, 10), sharex=True, sharey=True)
    for axis, case_name in zip(axes.ravel(), cases_D):
        shown = np.ma.masked_where(tbr_maps_D[case_name] <= 0, tbr_maps_D[case_name])
        image = axis.pcolormesh(x_edges_cm, z_edges_cm, shown, cmap="viridis",
                                norm=LogNorm(vmin=largest * 1e-4, vmax=largest))
        # Thin blanket outline: outer rectangle and inner (first-wall) boundary on each side
        for side, sign in (("left", -1), ("right", 1)):
            x_min, x_max, z_min, z_max = mirror_box(blanket_box_Rz, sign)
            axis.plot([x_min, x_max, x_max, x_min, x_min], [z_min, z_min, z_max, z_max, z_min],
                      color="black", linewidth=0.6)
            wall_points = np.vstack([wall_outer_outlines[side], wall_outer_outlines[side][:1]])
            axis.plot(wall_points[:, 0], wall_points[:, 1], color="black", linewidth=0.6)
        axis.set(aspect="equal", xlim=(x_edges_cm[0], x_edges_cm[-1]), ylim=(z_edges_cm[0], z_edges_cm[-1]))
        axis.set_title(f"{cases[case_name]['label']}\nTBR = {tbr_D[case_name][0]:.3f} ± {tbr_D[case_name][1]:.3f}",
                       fontsize=10)
    for axis in axes[1]:
        axis.set_xlabel("x [cm]")
    for axis in axes[:, 0]:
        axis.set_ylabel("z [cm]")
    figure.colorbar(image, ax=axes, shrink=0.6,
                    label="Contribution to the total TBR from each x–z bin\n(tritium per source neutron; "
                          "the bins of a panel add up to its TBR)")
    figure.suptitle(f"D: where tritium is bred, Parameterized slab (blanket only, {x_edges_cm[1] - x_edges_cm[0]:g} cm × "
                    f"{z_edges_cm[1] - z_edges_cm[0]:g} cm x–z bins, log colour scale)\n{result_label}")
    save_figure(figure, run_directory / "D_tbr_xz_maps.png")


# %% [markdown]
# ### D6. Plot: tritium breeding along the midplane *(plot)*
#
# A cut through the D3 maps at the midplane, plotted against the distance from
# the machine axis. In the x–z mesh z = 0 is a bin edge, so the two rows next
# to it (z = −20 to 0 cm and 0 to +20 cm) are added to make one **band from
# z = −20 to +20 cm**.
#
# The slab has two mirror halves, left (x < 0) and right (x > 0), and x = 0
# is also a bin edge. The bin at −x and the bin at +x have the same |x|, so
# their values are added: each point includes **both mirror halves**. Each
# point is plotted at the centre of its 10 cm |x| bin. Going outwards: the
# inboard blanket, then a drop to zero across the plasma cavity (no blanket
# there), then the outboard blanket.
#
# These are contributions from the 40 cm midplane band only; they do not add up
# to the whole-blanket TBR, which is in D3 and D4. No error bars: the added bins
# share the same histories, and their covariance is not saved, so the 1σ of the
# sum is not known. Each bin's own 1σ is in `D_tbr_xz.csv`.

# %%
if run_D:
    i_z_zero = int(np.argmin(np.abs(z_edges_cm)))    # index of the z = 0 edge
    i_x_zero = int(np.argmin(np.abs(x_edges_cm)))    # index of the x = 0 edge
    if z_edges_cm[i_z_zero] != 0.0 or x_edges_cm[i_x_zero] != 0.0:
        raise RuntimeError("z = 0 or x = 0 is not a mesh edge, so the bins cannot be paired.")
    if not np.array_equal(-x_edges_cm[::-1], x_edges_cm):
        raise RuntimeError("The x bins are not mirror images about x = 0, so -x and +x cannot be paired.")
    band_low_cm = z_edges_cm[i_z_zero - 1]
    band_high_cm = z_edges_cm[i_z_zero + 1]
    abs_x_edges_cm = x_edges_cm[i_x_zero:]                   # 0, 10, ..., 460 cm
    abs_x_centers_cm = (abs_x_edges_cm[:-1] + abs_x_edges_cm[1:]) / 2

    figure, axis = plt.subplots(figsize=(7, 4.5))
    for case_name in cases_D:
        # Row i_z_zero - 1 is just below z = 0, row i_z_zero just above it
        midplane_tbr = tbr_maps_D[case_name][i_z_zero - 1] + tbr_maps_D[case_name][i_z_zero]
        right_half = midplane_tbr[i_x_zero:]                 # x = 0 to +460 cm, in order of |x|
        left_half = midplane_tbr[:i_x_zero][::-1]            # x = 0 to -460 cm, reversed into order of |x|
        both_halves = right_half + left_half
        liquid = "FLiBe" if case_name in cases_D_flibe else "Pb–17Li"
        linestyle = "-" if case_name.endswith("natural") else "--"
        axis.plot(abs_x_centers_cm, both_halves, linestyle, marker=".", markersize=4, color=liquid_colors[liquid],
                  label=cases[case_name]["label"])
        print(f"{case_name:>16}: midplane band holds {both_halves.sum():.4f} of the TBR {tbr_D[case_name][0]:.4f}")
    axis.set_xlim(abs_x_edges_cm[0], abs_x_edges_cm[-1])
    axis.set_ylim(bottom=0)
    axis.set(xlabel="Slab radius |x| [cm]", ylabel="TBR contribution per 10 cm radial bin",
             title=f"D: midplane tritium breeding, slab (both halves), z = {band_low_cm:g} to "
                   f"+{band_high_cm:g} cm\n{result_label}")
    axis.legend(fontsize=8)
    axis.grid(alpha=0.3)
    save_figure(figure, run_directory / "D_tbr_midplane.png")


# %% [markdown]
# ## Output files *(files only)*

# %%
print(f"Run folder: {run_directory}")
for path in sorted(run_directory.iterdir()):
    print(f"   {path.name}")
