# %% [markdown]
# # Slab model of the tokamak vs the full DAGMC geometry (Part 1 first-wall flux)
#
# **The idea.** The real machine is a ring (a torus). A much simpler model is to
# take the vertical cut through the machine at y = 0 (the x–z picture), simplify
# its shapes, and **stretch that flat picture straight out along y**, like
# pushing play-dough through a shaped hole. That is an *extruded slab model*.
# Both halves of the cut (left, x < 0, and right, x > 0) are in it, with the
# central bore between them.
#
# The front and back faces of the slab (in y) are **mirrors** (reflective
# boundaries): a neutron that reaches them bounces back. So the slab behaves as
# if the flat cut went on forever in y. What the slab cannot do is curve around:
# in the real torus, a neutron leaving the inboard side can fly across the hole
# in the middle and hit the far wall. The comparison shows how much that matters.
#
# **What is compared.** The Part 1 answer: the average neutron flux in the whole
# tungsten first wall, and its energy spectrum. Same materials, nuclear data,
# energy bins, and isotropic thermal D–T source (10 keV ions) in both models:
#
# | Case | Geometry | Outside the vessel | Inside the vessel (plasma + gap) |
# | --- | --- | --- | --- |
# | `dagmc_air` | full CAD (DAGMC), with a separate interior-void volume | dry air | void |
# | `slab` | simplified extruded slab (this notebook) | dry air | void |
#
# Steps: **setup and export** (parameters, both models, checks, pictures) →
# **transport** (one cell, runs both cases) → **analysis** (fluxes, ratio, spectra).
#
# Prerequisites made once by the helper scripts in this folder:
# `build_interior_void_dagmc.py` (the DAGMC copy with an interior void) and
# `measure_reference_slice.py` (the measured outlines and dimensions).

# %%
import csv
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import shutil
import sys
import time

import matplotlib
running_as_script = "__file__" in globals()
if running_as_script:
    matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
from matplotlib.path import Path as OutlinePath
import numpy as np
import openmc
import openmc.lib

try:
    STUDY_DIRECTORY = Path(__file__).resolve().parent
except NameError:
    STUDY_DIRECTORY = Path.cwd()
    if (STUDY_DIRECTORY / "OPENMC" / "part_2_slab_comparison").is_dir():
        STUDY_DIRECTORY = STUDY_DIRECTORY / "OPENMC" / "part_2_slab_comparison"
GEOMETRY_DIRECTORY = STUDY_DIRECTORY.parent / "tokamak_dagmc"
sys.path.insert(0, str(GEOMETRY_DIRECTORY))
from materials import make_materials
from workflow import file_hash, load_config, nuclear_data_path, output_paths, require_validation, write_json


def save_figure(figure, path):
    """Save a figure, show it inline in a notebook, then free its memory."""
    figure.savefig(path, dpi=150, bbox_inches="tight")
    if not running_as_script:
        plt.show()
    plt.close(figure)


def polygon_area(points):
    """Area of a closed polygon from its (x, z) corner points (shoelace formula) [cm²]."""
    x, z = np.asarray(points)[:, 0], np.asarray(points)[:, 1]
    return abs(np.sum(x * np.roll(z, -1) - np.roll(x, -1) * z)) / 2


def xz_box(x_min, x_max, z_min, z_max):
    """Region inside an x–z rectangle. It has no ends in y; the slab faces bound it."""
    return +openmc.XPlane(x_min) & -openmc.XPlane(x_max) & +openmc.ZPlane(z_min) & -openmc.ZPlane(z_max)


def mirror_box(box_Rz, sign):
    """Turn an (R_min, R_max, z_min, z_max) box into x–z limits on the left (sign -1) or right (+1)."""
    R_min, R_max, z_min, z_max = box_Rz
    x_values = sorted([sign * R_min, sign * R_max])
    return x_values[0], x_values[1], z_min, z_max


def rectangle_area(box):
    return (box[1] - box[0]) * (box[3] - box[2])


# %% [markdown]
# ## Run settings
#
# The same transport settings are used for both cases. A **history** is one
# simulated source neutron followed until it is absorbed or escapes.
# 20 batches × 2,500 = **50,000 histories per case**, 100,000 in total (one
# tenth of the first comparison, which took about 10 minutes). The whole-wall
# flux scores in almost every history, so this still gives roughly 0.3–0.4%
# uncertainty per case. Multiply `particles_per_batch` by 10 for 500,000.
#
# `ion_temperature_eV` is the same assumed 10 keV as Part 1c and Part 2. It sets
# the spread of the D–T birth energies (mean ≈ 14.08 MeV, σ ≈ 0.24 MeV).

# %%
batches = 20
particles_per_batch = 2_500
threads = 8
seed = 42
run_transport = True

ion_temperature_eV = 10_000.0   # assumed uniform plasma ion temperature [eV] (10 keV), as in Part 1c
fusion_power_MW = 200.0         # only used to show physical units (n/cm²/s), as in Part 1c
energy_per_fusion_MeV = 17.6

# Same energy bins as Part 1c: one bin from 0 to 1e-5 eV, then 100 log bins up to 100 MeV.
energy_edges_eV = np.concatenate(([0.0], np.geomspace(1e-5, 1e8, 101)))

# %% [markdown]
# ## Slab geometry parameters
#
# Everything is given for the **right half** as (R, z) in cm, where R is the
# distance from the centre line x = 0. The left half is the mirror image
# (x = −R). All numbers come from the reference slice (`measure_reference_slice.py`,
# checked against the CAD layer scan and the mesh volumes); the comments give
# the CAD values. Cell regions, the source box, and tally volumes are all
# worked out from these numbers below, so you can edit them freely.
#
# Building order, from the plasma outwards:
#
# 1. **plasma** (void, neutrons born here) inside the **first-wall cavity**
#    (void gap around the plasma);
# 2. **tungsten first wall**: the cavity outline pushed outwards by
#    `first_wall_thickness_cm`;
# 3. **blanket**: a rectangle around the wall, touching it;
# 4. **vacuum vessel**: a frame of `vessel_thickness_cm` around the blanket;
# 5. **TF magnet**: a rectangular frame of `tf_thickness_cm` sitting directly on
#    the vessel (no air between them);
# 6. **CS**: one continuous block on the inboard face of the TF frame;
#    **PF/EF**: one continuous layer over the top, outboard, and bottom faces.
#    The central **bore** between the two CS blocks stays open (air).
#
# The magnet section of each half is therefore solid from the vessel outwards:
# vessel → TF → CS (one face) or PF/EF (three faces). Its outer edge is a rectangle.
#
# The blanket rectangle was chosen to hold **9.70 m² of blanket per side**, the
# same as the CAD slice (9.69 m²): inboard face kept at the CAD 208 cm, and the
# same 62 cm of blanket beyond the wall on the outboard side, top, and bottom.
# The TF keeps the CAD leg thickness, so with no air gap it is a smaller frame
# than the CAD coil (6.78 vs 7.32 m² per side). The CS and PF/EF thicknesses
# were chosen so their areas match the CAD (1.29 and 2.73 m² per side).
#
# **Extrusion depth (normalization choice).** With mirror faces in y, the
# path length a neutron travels in the wall does not depend on the depth, so
# depth only sets the wall *volume* we divide by. For the baseline geometry we
# choose the depth that gives the slab wall the **same volume as the real
# DAGMC wall**:
#
# $$d_{\mathrm{eff}} = \frac{V_{\mathrm{wall,\ DAGMC}}}{A_{\mathrm{wall,\ left}} + A_{\mathrm{wall,\ right}}}
#   = \frac{6.2308\times10^{6}\ \mathrm{cm^3}}{2 \times 3253.3\ \mathrm{cm^2}} = 957.60\ \mathrm{cm}.$$
#
# **Keep `extrusion_depth_cm` fixed** when you test geometry changes, so a
# change in the answer comes from the geometry and not from a new normalization.
# The setup cell prints the depth the current geometry would need, for reference.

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

first_wall_thickness_cm = 3.0      # tungsten; CAD 3.0 cm (238.2–241.2 and 392.8–395.8 cm at z = 0)

blanket_inner_R_cm = 208.0         # CAD 208.0 at z = 0 (30 cm inboard blanket)
blanket_outer_R_cm = 458.1         # CAD blanket is a half-D reaching 502 cm at z = 0
blanket_bottom_z_cm = -274.8       # CAD -297.1 (bottom of the half-D)
blanket_top_z_cm = 274.1           # CAD 296.8
blanket_target_area_m2 = 9.70      # only checked and printed, not used to build anything

vessel_thickness_cm = 3.0          # CAD 3.0 (205.0–208.0 and 502.0–505.0 at z = 0)

# Magnet section: TF frame on the vessel, CS on its inboard face, PF/EF on the other three faces.
tf_thickness_cm = 38.2             # CAD inboard leg 112.0–150.2; outboard 38.0; top 38.4
cs_thickness_cm = 19.3             # CAD CS is 30.6 thick (44.6–75.2) in 5 blocks; 19.3 matches its 1.29 m² area
pf_thickness_cm = 20.4             # CAD PF/EF are 7 separate coils; 20.4 matches their 2.73 m² area

air_padding_cm = 50.0              # dry air beyond the outermost part; same padding as the DAGMC model
extrusion_depth_cm = 957.60        # NORMALIZATION CHOICE: V_wall(DAGMC) / slab wall area, baseline; keep fixed

# %% [markdown]
# ## Reference data, materials, and nuclear data
#
# - `dagmc_validation.json`: the validated mesh (volumes, bounding box).
# - `geometry/interior_void_dagmc.json`: the comparison DAGMC copy with an
#   interior-void volume (36); its implicit complement is cell 37.
# - `geometry/reference_slice.json`: areas and dimensions measured from the CAD slice.
#
# Materials are the Part 1 recipes from `../tokamak_dagmc/materials.py`
# (tungsten wall, Fe–Cr–Ni steel blanket and vessel, Cu/steel magnets), plus
# **dry air** (PNNL-15870 Rev. 2, "Air, dry (near sea level)", 0.001205 g/cm³)
# for the space outside the vessel in both models.

# %%
config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
inspection = json.loads((geometry_paths["reports"] / "step_inspection.json").read_text())
interior_void = json.loads((STUDY_DIRECTORY / "geometry" / "interior_void_dagmc.json").read_text())
reference = json.loads((STUDY_DIRECTORY / "geometry" / "reference_slice.json").read_text())
interior_void_h5m = STUDY_DIRECTORY / "geometry" / "tokamak_interior_void.h5m"
if file_hash(interior_void_h5m) != interior_void["h5m_sha256"]:
    raise RuntimeError("tokamak_interior_void.h5m changed after it was checked; rebuild it.")
if interior_void["built_from"]["validated_h5m_sha256"] != validation["h5m_sha256"]:
    raise RuntimeError("The interior-void copy was built from a different validated mesh.")

materials = make_materials(config)
cross_sections = nuclear_data_path(config)
element_data = cross_sections if cross_sections and Path(cross_sections).is_file() else None
air = openmc.Material(name="dry_air")
air.add_element("N", 0.755268, "wo", cross_sections=element_data)
air.add_element("O", 0.231781, "wo", cross_sections=element_data)
air.add_element("Ar", 0.012827, "wo", cross_sections=element_data)
air.add_element("C", 0.000124, "wo", cross_sections=element_data)
air.set_density("g/cm3", 0.001205)
materials.append(air)
material_by_name = {material.name: material for material in materials}
wall_material = material_by_name["first_wall"]

if not element_data:
    raise RuntimeError(f"Nuclear data not found at {cross_sections}. See the top-level README.md.")
library = openmc.data.DataLibrary.from_xml(cross_sections)
for material in materials:
    for nuclide in material.get_nuclides():
        entry = library.get_by_material(nuclide)
        if entry is None or not Path(entry["path"]).is_file():
            raise RuntimeError(f"Nuclear data are missing for {nuclide}.")
print(f"Nuclear data found for all nuclides in {cross_sections}")
for material in materials:
    print(f"  {material.name:>14}: {material.density:g} g/cm³")

# %% [markdown]
# ## Reference model: full DAGMC geometry with air outside the vessel
#
# This is the same tokamak as Part 1c, from the comparison copy of the mesh.
# Its parts keep their Part 1 materials. Two cells are void: the plasma
# (cell 16) and the new interior void (cell 36, the gap between plasma and
# wall). The **implicit complement** (cell 37: the bore, the spaces between
# magnets, and everything out to the padded vacuum box) is filled with dry air
# using an OpenMC material override. The box around the mesh has the same
# 50 cm padding as before.

# %%
stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
run_directory = STUDY_DIRECTORY / "outputs" / f"slab_vs_dagmc_{stamp}"
case_directories = {"slab": run_directory / "cases" / "slab",
                    "dagmc_air": run_directory / "cases" / "dagmc_air"}
for case_directory in case_directories.values():
    case_directory.mkdir(parents=True)

dagmc_mesh_file = case_directories["dagmc_air"] / "tokamak_interior_void.h5m"
shutil.copy2(interior_void_h5m, dagmc_mesh_file)
if file_hash(dagmc_mesh_file) != interior_void["h5m_sha256"]:
    raise RuntimeError("The copied mesh does not match the checked comparison mesh.")

implicit_complement_id = interior_void["implicit_complement_cell_id"]   # 37
dagmc_universe = openmc.DAGMCUniverse(dagmc_mesh_file)
dagmc_universe.add_cell(openmc.DAGMCCell(cell_id=implicit_complement_id, fill=air))
dagmc_geometry = openmc.Geometry(dagmc_universe.bounded_universe(
    bounded_type="box", boundary_type="vacuum", padding_distance=config["openmc"]["boundary_padding_cm"]))

dagmc_wall_volume_cm3 = 0.0
dagmc_plasma_ids = []
for check in interior_void["volume_checks"]:
    if check["material"] == "first_wall":
        dagmc_wall_volume_cm3 += check["signed_volume_cm3"]
    if check["material"] == "Vacuum":
        dagmc_plasma_ids.append(check["id"])
# Cell objects that only name the DAGMC plasma cell for the source. They are made here,
# before the slab cells get automatic IDs, so the IDs cannot clash.
dagmc_plasma_domains = [openmc.Cell(cell_id=cell_id) for cell_id in dagmc_plasma_ids]
print(f"DAGMC first-wall mesh volume: {dagmc_wall_volume_cm3:.6e} cm³; plasma cell(s): {dagmc_plasma_ids}; "
      f"air in implicit complement cell {implicit_complement_id}")

# %% [markdown]
# ## Build the slab geometry
#
# For each half (sign −1 = left, +1 = right):
#
# - `openmc.model.Polygon(..., basis="xz")` makes a shape in the x–z plane that
#   goes on forever in y. `-polygon` means "inside", `+polygon` "outside".
# - `cavity.offset(t)` pushes the cavity outline outwards by t, giving the outer
#   surface of a wall of thickness t.
# - Rectangles (`xz_box`) make the blanket, vessel, TF frame, CS and PF/EF.
#   A frame is "inside the outer rectangle and not inside the inner one" (`~`).
#   Each layer starts exactly where the one inside it ends, so they touch.
# - The PF/EF layer is "inside the magnet rectangle, but not in the TF frame
#   rectangle and not in the CS block", which leaves a U shape over the top,
#   outboard side, and bottom.
#
# The plasma is scaled about its own area centre by `plasma_scale`. One dry-air
# cell fills everything outside the two magnet sections: the bore in the middle
# (it crosses x = 0, so the centre is modelled once for both halves) and the
# padding out to the vacuum boundary.

# %%
plasma_points = np.array(plasma_outline_Rz_cm, dtype=float)
cavity_points = np.array(cavity_outline_Rz_cm, dtype=float)
plasma_x, plasma_z = plasma_points[:, 0], plasma_points[:, 1]
cross = plasma_x * np.roll(plasma_z, -1) - np.roll(plasma_x, -1) * plasma_z
plasma_centre = np.array([np.sum((plasma_x + np.roll(plasma_x, -1)) * cross),
                          np.sum((plasma_z + np.roll(plasma_z, -1)) * cross)]) / (3 * np.sum(cross))
plasma_points = plasma_centre + plasma_scale * (plasma_points - plasma_centre)

# Layer positions, worked out from the parameters (right half, R and z in cm).
vessel_inner_R = blanket_inner_R_cm - vessel_thickness_cm
vessel_outer_R = blanket_outer_R_cm + vessel_thickness_cm
vessel_bottom_z = blanket_bottom_z_cm - vessel_thickness_cm
vessel_top_z = blanket_top_z_cm + vessel_thickness_cm
# Boxes are (R_min, R_max, z_min, z_max). The TF frame's inner edge is the vessel's outer edge.
vessel_box_Rz = (vessel_inner_R, vessel_outer_R, vessel_bottom_z, vessel_top_z)
tf_box_Rz = (vessel_inner_R - tf_thickness_cm, vessel_outer_R + tf_thickness_cm,
             vessel_bottom_z - tf_thickness_cm, vessel_top_z + tf_thickness_cm)
magnet_box_Rz = (tf_box_Rz[0] - cs_thickness_cm, tf_box_Rz[1] + pf_thickness_cm,
                 tf_box_Rz[2] - pf_thickness_cm, tf_box_Rz[3] + pf_thickness_cm)
cs_box_Rz = (magnet_box_Rz[0], tf_box_Rz[0], magnet_box_Rz[2], magnet_box_Rz[3])
bore_radius = magnet_box_Rz[0]
outermost_R = magnet_box_Rz[1]
lowest_z = magnet_box_Rz[2]
highest_z = magnet_box_Rz[3]

# Boundaries: mirrors at the front and back of the extrusion, vacuum around the air in x and z.
y_front = openmc.YPlane(-extrusion_depth_cm / 2, boundary_type="reflective")
y_back = openmc.YPlane(extrusion_depth_cm / 2, boundary_type="reflective")
x_low = openmc.XPlane(-(outermost_R + air_padding_cm), boundary_type="vacuum")
x_high = openmc.XPlane(outermost_R + air_padding_cm, boundary_type="vacuum")
z_low = openmc.ZPlane(lowest_z - air_padding_cm, boundary_type="vacuum")
z_high = openmc.ZPlane(highest_z + air_padding_cm, boundary_type="vacuum")
inside_slab = +y_front & -y_back
inside_air_box = inside_slab & +x_low & -x_high & +z_low & -z_high

slab_cells = []
slab_parts = {}          # slab_parts[side][name] = cell, for probes and the source
slab_area_cm2 = {}       # slab_area_cm2[side][name] = cross-section area
slab_outlines = {}       # x–z corner points of each polygon, for plots
outer_envelopes = []     # regions that the outside air must avoid
for side, sign in (("left", -1), ("right", 1)):
    plasma_polygon = openmc.model.Polygon(plasma_points * [sign, 1], basis="xz")
    cavity_polygon = openmc.model.Polygon(cavity_points * [sign, 1], basis="xz")
    wall_outer_polygon = cavity_polygon.offset(first_wall_thickness_cm)

    blanket_box = mirror_box((blanket_inner_R_cm, blanket_outer_R_cm, blanket_bottom_z_cm, blanket_top_z_cm), sign)
    vessel_box = mirror_box(vessel_box_Rz, sign)
    tf_box = mirror_box(tf_box_Rz, sign)
    cs_box = mirror_box(cs_box_Rz, sign)
    magnet_box = mirror_box(magnet_box_Rz, sign)
    blanket_region = xz_box(*blanket_box)
    vessel_region = xz_box(*vessel_box)
    tf_region = xz_box(*tf_box)
    cs_region = xz_box(*cs_box)
    magnet_region = xz_box(*magnet_box)

    parts = {
        "plasma": openmc.Cell(name=f"plasma_{side}", region=-plasma_polygon & inside_slab),
        "gap": openmc.Cell(name=f"inner_gap_{side}", region=-cavity_polygon & +plasma_polygon & inside_slab),
        "first_wall": openmc.Cell(name=f"first_wall_{side}", fill=wall_material,
                                  region=-wall_outer_polygon & +cavity_polygon & inside_slab),
        "blanket": openmc.Cell(name=f"blanket_{side}", fill=material_by_name["shielding"],
                               region=blanket_region & +wall_outer_polygon & inside_slab),
        "vessel": openmc.Cell(name=f"vessel_{side}", fill=material_by_name["vacuum_vessel"],
                              region=vessel_region & ~blanket_region & inside_slab),
        "tf": openmc.Cell(name=f"tf_frame_{side}", fill=material_by_name["tf_coils"],
                          region=tf_region & ~vessel_region & inside_slab),
        "cs": openmc.Cell(name=f"cs_{side}", fill=material_by_name["cs_magnet"],
                          region=cs_region & inside_slab),
        "pf": openmc.Cell(name=f"pf_ef_{side}", fill=material_by_name["pf_coils"],
                          region=magnet_region & ~tf_region & ~cs_region & inside_slab),
    }
    outer_envelopes.append(magnet_region)
    slab_parts[side] = parts
    slab_cells.extend(parts.values())

    plasma_area = polygon_area(plasma_polygon.points)
    cavity_area = polygon_area(cavity_polygon.points)
    wall_outer_area = polygon_area(wall_outer_polygon.points)
    slab_area_cm2[side] = {
        "plasma": plasma_area, "gap": cavity_area - plasma_area, "cavity": cavity_area,
        "first_wall": wall_outer_area - cavity_area,
        "blanket": rectangle_area(blanket_box) - wall_outer_area,
        "vessel": rectangle_area(vessel_box) - rectangle_area(blanket_box),
        "tf": rectangle_area(tf_box) - rectangle_area(vessel_box),
        "cs": rectangle_area(cs_box),
        "pf": rectangle_area(magnet_box) - rectangle_area(tf_box) - rectangle_area(cs_box),
    }
    slab_outlines[side] = {"plasma": plasma_polygon.points, "cavity": cavity_polygon.points,
                           "wall_outer": wall_outer_polygon.points,
                           "boxes": [blanket_box, vessel_box, tf_box, cs_box, magnet_box]}

    # Shape checks: the plasma must sit inside the cavity, and the wall inside the blanket.
    if not OutlinePath(cavity_polygon.points).contains_points(plasma_polygon.points).all():
        raise RuntimeError(f"{side}: the plasma pokes out of the first-wall cavity.")
    wall_x, wall_z = wall_outer_polygon.points[:, 0], wall_outer_polygon.points[:, 1]
    if not (blanket_box[0] < wall_x.min() and wall_x.max() < blanket_box[1]
            and blanket_box[2] < wall_z.min() and wall_z.max() < blanket_box[3]):
        raise RuntimeError(f"{side}: the first wall pokes out of the blanket rectangle.")

air_region = inside_air_box
for envelope in outer_envelopes:
    air_region = air_region & ~envelope
slab_cells.append(openmc.Cell(name="air_outside_and_bore", fill=air, region=air_region))
slab_geometry = openmc.Geometry(openmc.Universe(cells=slab_cells))

# Layout checks: layers have positive thickness, and nothing but air crosses the centre line.
if min(vessel_thickness_cm, tf_thickness_cm, cs_thickness_cm, pf_thickness_cm) <= 0:
    raise RuntimeError("Every vessel and magnet layer needs a positive thickness.")
if bore_radius <= 0:
    raise RuntimeError("The CS crosses x = 0; the central bore must stay open.")

# Areas and volumes (both halves) from the parameters.
slab_wall_area_cm2 = slab_area_cm2["left"]["first_wall"] + slab_area_cm2["right"]["first_wall"]
slab_wall_volume_cm3 = slab_wall_area_cm2 * extrusion_depth_cm
slab_plasma_volume_cm3 = (slab_area_cm2["left"]["plasma"] + slab_area_cm2["right"]["plasma"]) * extrusion_depth_cm
depth_for_equal_wall_volume = dagmc_wall_volume_cm3 / slab_wall_area_cm2
print(f"{'part':>14} {'area per side [m²]':>19} {'volume, both sides [m³]':>24}")
for name in ["plasma", "gap", "first_wall", "blanket", "vessel", "tf", "cs", "pf"]:
    area = slab_area_cm2["right"][name]
    print(f"{name:>14} {area / 1e4:19.4f} {2 * area * extrusion_depth_cm / 1e6:24.3f}")
print(f"Blanket area per side: {slab_area_cm2['right']['blanket'] / 1e4:.3f} m² (target {blanket_target_area_m2} m²)")
print(f"Slab first-wall volume (tally volume): {slab_wall_volume_cm3:.6e} cm³ "
      f"= {slab_wall_area_cm2:.1f} cm² × {extrusion_depth_cm} cm")
print(f"Depth that would make the slab wall volume equal the DAGMC wall: {depth_for_equal_wall_volume:.2f} cm "
      f"(fixed depth in use: {extrusion_depth_cm} cm)")
print(f"Plasma volume (information only; results are per source neutron): slab {slab_plasma_volume_cm3:.4e} cm³, DAGMC {sum(c['signed_volume_cm3'] for c in interior_void['volume_checks'] if c['material'] == 'Vacuum'):.4e} cm³")
print("Right half, outer edges of each layer (R_min, R_max, z_min, z_max) [cm]:")
for name, box in (("blanket", (blanket_inner_R_cm, blanket_outer_R_cm, blanket_bottom_z_cm, blanket_top_z_cm)),
                  ("vessel", vessel_box_Rz), ("TF frame", tf_box_Rz), ("CS block", cs_box_Rz),
                  ("magnet section", magnet_box_Rz)):
    print(f"  {name:>15}: R {box[0]:6.1f} to {box[1]:6.1f}, z {box[2]:7.1f} to {box[3]:6.1f}")
print(f"Central bore (air) between the two CS blocks: x = ±{bore_radius:.1f} cm")
print(f"Air box: x ±{outermost_R + air_padding_cm:.1f} cm, z {lowest_z - air_padding_cm:.1f} to "
      f"{highest_z + air_padding_cm:.1f} cm; mirrors at y = ±{extrusion_depth_cm / 2:.2f} cm")

# %% [markdown]
# ## How the slab compares with the CAD slice
#
# Areas are per side (one half of the y = 0 cut). CAD areas are pixel counts of
# the reference slice; the 3 cm wall and vessel are only ~3 pixels thick, so
# their pixel areas read a few % low (the wall row also lists the area implied
# by the DAGMC wall volume). Radii are at z = 0 from the exact CAD layer scan.
# The TF magnet in the CAD is 18 separate D-shaped coils; at y = 0 the cut goes
# through one coil on each side, and the slab turns that into a rectangular frame.

# %%
cad_areas = reference["areas_m2"]["right"]
# Thin layers: CAD area implied by the mesh volume, area = V / (2π R̄), with R̄ from the pixels [m²].
cad_wall_area_from_volume = (dagmc_wall_volume_cm3 / 1e4
                             / (2 * math.pi * reference["pappus_checks"]["right_wall"]["mean_radius_cm"]))
cad_vessel_area_from_volume = (reference["dagmc_volumes_cm3"]["vessel"] / 1e4
                               / (2 * math.pi * reference["pappus_checks"]["right_vessel"]["mean_radius_cm"]))
cad_void_regions = sorted(reference["void_regions"], key=lambda region: region["area_m2"])
cad_bbox_cm = {}
for component in inspection["components"]:
    cad_bbox_cm[component["tag"]] = {"min": [value / 10 for value in component["bbox_mm"]["min"]],
                                     "max": [value / 10 for value in component["bbox_mm"]["max"]]}
right_slab_area = {name: value / 1e4 for name, value in slab_area_cm2["right"].items()}
wall_outer_right = slab_outlines["right"]["wall_outer"]
wall_outer_R_at_midplane = wall_outer_right[np.argmin(np.abs(wall_outer_right[:, 1])), 0]

comparison_rows = [
    # quantity, unit, CAD reference, slab, note
    ("plasma area", "m²", cad_areas["plasma"], right_slab_area["plasma"], "traced outline × plasma_scale"),
    ("gap area (plasma to wall)", "m²", cad_void_regions[0]["area_m2"], right_slab_area["gap"], ""),
    ("first-wall area", "m²", cad_wall_area_from_volume, right_slab_area["first_wall"],
     f"CAD from DAGMC volume / (2π R̄); pixel count {cad_areas['wall']:.3f}"),
    ("blanket area", "m²", cad_areas["blanket"], right_slab_area["blanket"], "rectangle minus wall + cavity"),
    ("vessel area", "m²", cad_vessel_area_from_volume, right_slab_area["vessel"],
     f"CAD from DAGMC volume / (2π R̄); pixel count {cad_areas['vessel']:.3f}"),
    ("air between vessel and TF", "m²", cad_void_regions[2]["area_m2"], 0.0, "slab: TF sits on the vessel"),
    ("TF area (one coil cut)", "m²", cad_areas["tf"], right_slab_area["tf"], "D-ring -> rectangular frame on the vessel"),
    ("CS area", "m²", cad_areas["cs"], right_slab_area["cs"], "5 blocks -> one block"),
    ("PF/EF area", "m²", cad_areas["pf"], right_slab_area["pf"], "7 coils -> one U-shaped layer"),
    ("first-wall thickness", "cm", 3.0, first_wall_thickness_cm, ""),
    ("blanket inner R", "cm", 208.0, blanket_inner_R_cm, ""),
    ("blanket outer R at z = 0", "cm", 502.0, blanket_outer_R_cm, ""),
    ("blanket behind outboard wall at z = 0", "cm", 502.0 - 395.8, blanket_outer_R_cm - wall_outer_R_at_midplane, ""),
    ("blanket top z", "cm", cad_bbox_cm["shielding"]["max"][2], blanket_top_z_cm, ""),
    ("blanket bottom z", "cm", cad_bbox_cm["shielding"]["min"][2], blanket_bottom_z_cm, ""),
    ("vessel thickness", "cm", 3.0, vessel_thickness_cm, ""),
    ("vessel outer R at z = 0", "cm", 505.0, vessel_outer_R, ""),
    ("vessel top z", "cm", cad_bbox_cm["vacuum_vessel"]["max"][2], vessel_top_z, ""),
    ("TF inboard leg inner R", "cm", 112.0, tf_box_Rz[0], ""),
    ("TF inboard leg outer R", "cm", 150.2, vessel_inner_R, "slab: touches the vessel"),
    ("TF outboard leg inner R at z = 0", "cm", 564.0, vessel_outer_R, "slab: touches the vessel"),
    ("TF outboard leg outer R at z = 0", "cm", 602.0, tf_box_Rz[1], ""),
    ("TF top inner z", "cm", 331.3, vessel_top_z, "CAD measured at the top of the D"),
    ("TF top outer z", "cm", cad_bbox_cm["tf_coils"]["max"][2], tf_box_Rz[3], ""),
    ("TF thickness", "cm", 38.2, tf_thickness_cm, "CAD 38.2 inboard, 38.0 outboard, 38.4 top"),
    ("bore radius (CS inner R)", "cm", 44.6, bore_radius, ""),
    ("CS outer R", "cm", 75.2, cs_box_Rz[1], ""),
    ("CS thickness", "cm", 75.2 - 44.6, cs_thickness_cm, ""),
    ("CS top z", "cm", 287.5, cs_box_Rz[3], "CAD: top of the highest CS block"),
    ("CS to TF air gap", "cm", 112.0 - 75.2, 0.0, "slab: CS touches the TF"),
    ("lowest top-PF coil bottom z", "cm", 348.9, tf_box_Rz[3], "CAD PF sit 8–42 cm above the D-shaped TF"),
    ("outboard PF inner R", "cm", 554.5, tf_box_Rz[1], ""),
    ("outermost R of any part", "cm", cad_bbox_cm["pf_coils"]["max"][0], outermost_R, ""),
    ("highest z of any part", "cm", cad_bbox_cm["pf_coils"]["max"][2], highest_z, ""),
]
geometry_table = []
print(f"{'quantity':>38} {'unit':>4} {'CAD':>9} {'slab':>9} {'slab-CAD':>9} {'%':>7}  note")
for quantity, unit, cad_value, slab_value, note in comparison_rows:
    difference = slab_value - cad_value
    percent = 100 * difference / cad_value if cad_value != 0 else math.nan
    geometry_table.append([quantity, unit, round(cad_value, 4), round(slab_value, 4),
                           round(difference, 4), round(percent, 2), note])
    print(f"{quantity:>38} {unit:>4} {cad_value:9.3f} {slab_value:9.3f} {difference:+9.3f} {percent:+7.1f}  {note}")
with (run_directory / "geometry_comparison.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(["quantity", "unit", "cad_reference", "slab", "slab_minus_cad", "percent_difference", "note"])
    writer.writerows(geometry_table)

# %% [markdown]
# ## Source, settings, and tallies (identical in both models)
#
# **Source.** Isotropic neutrons with OpenMC's thermal D–T birth spectrum at
# 10 keV, born uniformly by volume in the plasma, weight 1 (results are per
# source neutron):
#
# - *DAGMC:* the Part 1c method: random points in a cylinder around the torus
#   plasma, keeping only points inside the plasma cell.
# - *Slab:* random points in one box that covers **both** slab plasmas (its size
#   comes from the plasma outline), keeping only points inside either plasma
#   cell. Both halves therefore share one source, and each gets births in
#   proportion to its volume.
#
# **Tallies.** Exactly as in Part 1c: track-length neutron flux in the tungsten
# material, once as a single total and once in energy bins. The material
# filter puts **both slab walls into one aggregate bin**, just like the whole
# toroidal wall in DAGMC. Raw unit: cm of path per source neutron; dividing by
# each model's own wall volume gives the average flux in cm⁻² per source neutron.

# %%
source_energy = openmc.stats.fusion_neutron_spectrum(ion_temp=ion_temperature_eV, reactants="DT")
if not 13.5e6 < source_energy.mean_value < 14.5e6:
    raise RuntimeError("The birth spectrum should be centred near 14 MeV for D-T; check reactants.")
print(f"Birth spectrum: mean {source_energy.mean_value / 1e6:.4f} MeV, std dev {source_energy.std_dev / 1e6:.4f} MeV")

for component in inspection["components"]:
    if component["tag"] == "Vacuum":
        plasma_box_mm = component["bbox_mm"]
plasma_lower = np.array(plasma_box_mm["min"]) * config["units"]["imported_to_cm"]
plasma_upper = np.array(plasma_box_mm["max"]) * config["units"]["imported_to_cm"]
dagmc_space = openmc.stats.CylindricalIndependent(
    # Cylindrical volume contains r*dr, so uniform volume needs p(r) proportional to r.
    r=openmc.stats.PowerLaw(0.0, max(plasma_upper[0] - plasma_lower[0], plasma_upper[1] - plasma_lower[1]) / 2, 1.0),
    phi=openmc.stats.Uniform(0.0, 2 * math.pi),
    z=openmc.stats.Uniform(plasma_lower[2], plasma_upper[2]),
    origin=((plasma_lower[0] + plasma_upper[0]) / 2, (plasma_lower[1] + plasma_upper[1]) / 2, 0.0),
)
dagmc_source = openmc.IndependentSource(
    space=dagmc_space, angle=openmc.stats.Isotropic(), energy=source_energy,
    constraints={"domains": dagmc_plasma_domains, "rejection_strategy": "resample"},
)
dagmc_source.strength = 1.0

slab_plasma_R_max = plasma_points[:, 0].max()
slab_source_box = openmc.stats.Box(
    (-slab_plasma_R_max, -extrusion_depth_cm / 2, plasma_points[:, 1].min()),
    (slab_plasma_R_max, extrusion_depth_cm / 2, plasma_points[:, 1].max()))
slab_source = openmc.IndependentSource(
    space=slab_source_box, angle=openmc.stats.Isotropic(), energy=source_energy,
    constraints={"domains": [slab_parts["left"]["plasma"], slab_parts["right"]["plasma"]],
                 "rejection_strategy": "resample"},
)
slab_source.strength = 1.0
source_box_area = 2 * slab_plasma_R_max * (plasma_points[:, 1].max() - plasma_points[:, 1].min())
print(f"Slab source box: x ±{slab_plasma_R_max:.1f} cm, z {plasma_points[:, 1].min():.1f} to "
      f"{plasma_points[:, 1].max():.1f} cm; about {100 * 2 * slab_area_cm2['right']['plasma'] / source_box_area:.0f}% "
      "of sampled points land in a plasma")

models = {}
for case, geometry, source in (("slab", slab_geometry, slab_source), ("dagmc_air", dagmc_geometry, dagmc_source)):
    settings = openmc.Settings()
    settings.run_mode = "fixed source"
    settings.source = source
    settings.particles = particles_per_batch
    settings.batches = batches
    settings.seed = seed
    settings.max_lost_particles = 1          # a lost particle means a geometry problem
    settings.rel_max_lost_particles = 1e-9
    settings.output = {"summary": True, "tallies": False}
    settings.statepoint = {"batches": [batches]}
    settings.sourcepoint = {"write": False}

    wall_filter = openmc.MaterialFilter([wall_material])
    neutron_filter = openmc.ParticleFilter(["neutron"])
    total_flux = openmc.Tally(name="first_wall_total_flux")
    total_flux.filters = [wall_filter, neutron_filter]
    total_flux.scores = ["flux"]
    total_flux.estimator = "tracklength"
    spectrum = openmc.Tally(name="first_wall_energy_flux")
    spectrum.filters = [wall_filter, neutron_filter, openmc.EnergyFilter(energy_edges_eV)]
    spectrum.scores = ["flux"]
    spectrum.estimator = "tracklength"
    models[case] = openmc.Model(geometry, materials, settings, openmc.Tallies([total_flux, spectrum]))
wall_volume_cm3 = {"slab": slab_wall_volume_cm3, "dagmc_air": dagmc_wall_volume_cm3}

# %% [markdown]
# ## Export, check the fills with point probes, and draw both models
#
# Each model is written to its case folder and loaded into OpenMC's library
# (no transport). Then we ask OpenMC "which cell and material is at this
# point?" at test points. The run stops if any answer is wrong:
#
# - both plasmas and both inner gaps → **void**;
# - the central bore and the far outside → **dry air** (in DAGMC also the air
#   between vessel and TF, which the slab no longer has);
# - one point in each first wall and blanket → tungsten / blanket steel;
# - slab only: one point in the TF frame, the CS, and the PF/EF layer.
#
# The same library call colours a picture of each model by material. The
# figure puts the CAD slice, the DAGMC comparison model, and the slab on the
# **same axes**, so the shapes can be compared directly. Light blue = air,
# light grey = void.

# %%
slab_gap_R = (plasma_points[:, 0].max() + cavity_points[:, 0].max()) / 2
probe_points = {
    "slab": [
        ("plasma, left", (-plasma_centre[0], 0.0, plasma_centre[1]), "void"),
        ("plasma, right", (plasma_centre[0], 0.0, plasma_centre[1]), "void"),
        ("plasma, right, near a mirror face", (plasma_centre[0], 0.45 * extrusion_depth_cm, plasma_centre[1]), "void"),
        ("inner gap, left", (-slab_gap_R, 0.0, 0.0), "void"),
        ("inner gap, right", (slab_gap_R, 0.0, 0.0), "void"),
        ("central bore", (0.0, 0.0, 0.0), "dry_air"),
        ("air outside everything, left", (-(outermost_R + air_padding_cm / 2), 0.0, 0.0), "dry_air"),
        ("TF frame, right (outboard leg)", (tf_box_Rz[1] - tf_thickness_cm / 2, 0.0, 0.0), "tf_coils"),
        ("CS, left", (-(cs_box_Rz[0] + cs_box_Rz[1]) / 2, 0.0, 0.0), "cs_magnet"),
        ("PF/EF, right (top)", ((tf_box_Rz[0] + tf_box_Rz[1]) / 2, 0.0, tf_box_Rz[3] + pf_thickness_cm / 2), "pf_coils"),
        ("PF/EF, right (outboard)", (tf_box_Rz[1] + pf_thickness_cm / 2, 0.0, 0.0), "pf_coils"),
        ("first wall, right", ((cavity_points[:, 0].max() + wall_outer_R_at_midplane) / 2, 0.0, 0.0), "first_wall"),
        ("blanket, left", (-(wall_outer_R_at_midplane + 10.0), 0.0, 0.0), "shielding"),
    ],
    "dagmc_air": [
        ("plasma, left", (-297.0, 0.0, 0.0), "void"),
        ("plasma, right", (297.0, 0.0, 0.0), "void"),
        ("plasma, off the y = 0 plane", (0.0, 297.0, 0.0), "void"),
        ("inner gap, left", (-367.0, 0.0, 0.0), "void"),
        ("inner gap, right", (367.0, 0.0, 0.0), "void"),
        ("central bore", (0.0, 0.0, 0.0), "dry_air"),
        ("air between vessel and TF, right", (534.0, 0.0, 0.0), "dry_air"),
        ("air outside everything, left", (-640.0, 0.0, 0.0), "dry_air"),
        ("first wall, right", (394.3, 0.0, 0.0), "first_wall"),
        ("blanket, left", (-450.0, 0.0, 0.0), "shielding"),
    ],
}
plot_width = reference["picture"]["width_cm"]
plot_pixels = (1200, int(round(1200 * plot_width[1] / plot_width[0])))
material_name_by_id = {material.id: material.name for material in materials}
probe_rows = []
material_maps = {}
start_directory = Path.cwd()
for case, model in models.items():
    # init_lib writes the XML inputs into the current folder, loads them, and
    # writes a summary.h5 there, so do this inside the case folder.
    os.chdir(case_directories[case])
    model.init_lib(output=False, threads=threads)
    for label, point, expected in probe_points[case]:
        cell, instance = openmc.lib.find_cell(point)
        found = "void" if cell.fill is None else material_name_by_id[cell.fill.id]
        probe_rows.append([case, label, *point, cell.id, cell.name, found, expected, found == expected])
        print(f"{case:>9} | {label:<36} cell {cell.id:>4} {found:<12} {'ok' if found == expected else 'WRONG'}")
    # id_map gives, for every pixel, the cell ID [:, :, 0] and material ID [:, :, 2] (-1 = void).
    material_maps[case] = model.id_map(origin=(0.0, 0.0, 0.0), width=plot_width, pixels=plot_pixels, basis="xz")
    model.finalize_lib()
    os.chdir(start_directory)
with (run_directory / "fill_probes.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(["case", "probe", "x_cm", "y_cm", "z_cm", "cell_id", "cell_name", "found_fill",
                     "expected_fill", "correct"])
    writer.writerows(probe_rows)
if not all(row[-1] for row in probe_rows):
    raise RuntimeError("A fill probe found the wrong material; see fill_probes.csv.")

colors = {component["tag"]: component["color"] for component in config["components"]}
colors["dry_air"] = "#cfe6f5"
colors["void"] = "#f2f2f2"
labels = {"Vacuum": "plasma (void; neutrons born here)", "first_wall": "first wall (W)", "shielding": "blanket",
          "vacuum_vessel": "vacuum vessel", "tf_coils": "TF magnet", "pf_coils": "PF/EF coils",
          "cs_magnet": "CS", "dry_air": "dry air"}


# Colour each pixel by its material (material ID -1 means void), and the plasma cells in cyan.
plasma_cell_ids = {"dagmc_air": dagmc_plasma_ids,
                   "slab": [slab_parts["left"]["plasma"].id, slab_parts["right"]["plasma"].id]}
images = [mpimg.imread(geometry_paths["plots"] / "tokamak_xz_raw.png")]
for case in ("dagmc_air", "slab"):
    cell_ids, material_ids = material_maps[case][:, :, 0], material_maps[case][:, :, 2]
    image = np.ones(material_ids.shape + (3,))
    image[material_ids == -1] = to_rgb(colors["void"])
    for material_id, name in material_name_by_id.items():
        image[material_ids == material_id] = to_rgb(colors[name])
    image[np.isin(cell_ids, plasma_cell_ids[case])] = to_rgb(colors["Vacuum"])
    images.append(image)
extent = (-plot_width[0] / 2, plot_width[0] / 2, -plot_width[1] / 2, plot_width[1] / 2)
figure, axes = plt.subplots(2, 3, figsize=(20, 17), sharex="row", sharey="row",
                            gridspec_kw={"height_ratios": [1, 1.9]})
titles = ["CAD reference slice (validated mesh, original fills)", "DAGMC comparison model: air outside, void inside",
          "Slab model (dashed: slab outlines on the CAD)"]
for row, limits in enumerate([(extent[0], extent[1], extent[2], extent[3]), (0.0, extent[1], extent[2], extent[3])]):
    for column in range(3):
        axis = axes[row, column]
        axis.imshow(images[column], extent=extent, interpolation="nearest")
        axis.set_xlim(limits[0], limits[1])
        axis.set_ylim(limits[2], limits[3])
        axis.set_xlabel("x [cm]")
        axis.set_ylabel("z [cm]")
        axis.set_title(titles[column] if row == 0 else "Right half (x > 0)", fontsize=10)
    for side in ("left", "right"):
        for name in ("plasma", "cavity", "wall_outer"):
            points = np.vstack([slab_outlines[side][name], slab_outlines[side][name][:1]])
            axes[row, 0].plot(points[:, 0], points[:, 1], "k--", linewidth=0.6)
        for x_min, x_max, z_min, z_max in slab_outlines[side]["boxes"]:
            axes[row, 0].plot([x_min, x_max, x_max, x_min, x_min], [z_min, z_min, z_max, z_max, z_min],
                              "k--", linewidth=0.6)
handles = [Patch(color=colors[name], label=label) for name, label in labels.items()]
handles.append(Patch(color=colors["void"], label="void: gap inside the wall (original CAD slice: also outside)"))
handles.append(Patch(facecolor="white", edgecolor="0.6", label="outside the model (beyond the vacuum boundary)"))
figure.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9)
figure.suptitle("Same axes: CAD slice at y = 0, air-filled DAGMC comparison model, and extruded slab model")
figure.tight_layout(rect=(0, 0.04, 1, 0.97))
save_figure(figure, run_directory / "geometry_side_by_side.png")

neutrons_per_second = fusion_power_MW * 1e6 / (energy_per_fusion_MeV * 1e6 * openmc.data.JOULE_PER_EV)
run_summary = {
    "status": "prepared", "openmc_version": openmc.__version__, "cross_sections": cross_sections,
    "batches": batches, "particles_per_batch": particles_per_batch,
    "histories_per_case": batches * particles_per_batch, "threads": threads, "seed": seed,
    "source": {"angle": "isotropic", "energy": "openmc.stats.fusion_neutron_spectrum, DT",
               "ion_temperature_eV": ion_temperature_eV, "mean_eV": source_energy.mean_value,
               "std_dev_eV": source_energy.std_dev, "weight": 1.0,
               "slab": "uniform in volume over both slab plasma cells (one box, rejection)",
               "dagmc_air": "uniform in volume in the plasma cell (cylinder, rejection)"},
    "normalization": {
        "choice": "slab extrusion depth fixed so that, for the baseline slab, wall volume = DAGMC wall volume",
        "extrusion_depth_cm": extrusion_depth_cm,
        "depth_that_equalises_wall_volume_for_this_geometry_cm": depth_for_equal_wall_volume,
        "slab_wall_area_both_sides_cm2": slab_wall_area_cm2,
        "wall_volume_cm3": wall_volume_cm3,
        "fusion_power_MW": fusion_power_MW, "neutrons_per_second": neutrons_per_second},
    "slab_parameters": {
        "plasma_scale": plasma_scale, "first_wall_thickness_cm": first_wall_thickness_cm,
        "blanket_box_Rz_cm": [blanket_inner_R_cm, blanket_outer_R_cm, blanket_bottom_z_cm, blanket_top_z_cm],
        "vessel_thickness_cm": vessel_thickness_cm,
        "tf_thickness_cm": tf_thickness_cm, "cs_thickness_cm": cs_thickness_cm, "pf_thickness_cm": pf_thickness_cm,
        "vessel_box_Rz_cm": vessel_box_Rz, "tf_box_Rz_cm": tf_box_Rz, "cs_box_Rz_cm": cs_box_Rz,
        "magnet_box_Rz_cm": magnet_box_Rz, "bore_radius_cm": bore_radius, "air_padding_cm": air_padding_cm,
        "plasma_outline_Rz_cm": plasma_outline_Rz_cm, "cavity_outline_Rz_cm": cavity_outline_Rz_cm},
    "slab_areas_per_side_cm2": slab_area_cm2["right"],
    "dagmc": {"h5m": str(dagmc_mesh_file), "h5m_sha256": interior_void["h5m_sha256"],
              "implicit_complement_cell_id": implicit_complement_id, "implicit_complement_fill": "dry_air",
              "void_cells": dagmc_plasma_ids + [interior_void["interior_void_volume_id"]]},
    "fill_probes_passed": all(row[-1] for row in probe_rows),
    "air": {"density_g_cm3": 0.001205, "weight_fractions": {"N": 0.755268, "O": 0.231781, "Ar": 0.012827, "C": 0.000124},
            "source": "PNNL-15870 Rev. 2, Air (dry, near sea level)"},
    "cases": {case: {"directory": str(directory)} for case, directory in case_directories.items()},
}
write_json(run_directory / "run_summary.json", run_summary)
shutil.copy2(STUDY_DIRECTORY / "slab_comparison.py", run_directory / "slab_comparison.py")
print(f"Inputs, probes, tables, and pictures: {run_directory}")
print(f"Transport plan: {batches} batches × {particles_per_batch:,} = {batches * particles_per_batch:,} "
      f"histories per case, 2 cases, {threads} threads.")

# %% [markdown]
# ## Run transport (both cases)
#
# This cell runs the slab case and then the DAGMC case with the exported
# inputs. With `run_transport = False` it does nothing, and the analysis skips.

# %%
statepoints = {}
if run_transport:
    for case, case_directory in case_directories.items():
        start = time.time()
        openmc.run(cwd=case_directory, threads=threads)
        run_summary["cases"][case]["wall_seconds"] = time.time() - start
        statepoints[case] = case_directory / f"statepoint.{batches}.h5"
        run_summary["cases"][case]["status"] = "completed" if statepoints[case].is_file() else "no statepoint"
        write_json(run_directory / "run_summary.json", run_summary)
        print(f"{case}: finished in {run_summary['cases'][case]['wall_seconds']:.0f} s")

# %% [markdown]
# ## Compare the first-wall flux
#
# For each case: whole-wall flux = (tally mean) / (its own wall volume), in
# cm⁻² per source neutron, and the same for one standard deviation. Times
# $S \approx 7.09\times10^{19}$ n/s gives n cm⁻² s⁻¹ at 200 MW.
#
# **Ratio and its uncertainty.** The two runs are independent, so relative
# errors add in quadrature:
#
# $$\rho = \frac{\phi_{\mathrm{slab}}}{\phi_{\mathrm{DAGMC}}},\qquad
#   \frac{\sigma_\rho}{\rho} = \sqrt{\Big(\frac{\sigma_{\mathrm{slab}}}{\phi_{\mathrm{slab}}}\Big)^2
#   + \Big(\frac{\sigma_{\mathrm{DAGMC}}}{\phi_{\mathrm{DAGMC}}}\Big)^2}.$$
#
# If $|\rho - 1|$ is many times $\sigma_\rho$, the difference is real for these
# two models, not Monte Carlo noise. (Statistics cannot tell you about
# systematic differences such as the coarse mesh or the material recipes;
# those are the same in both cases here.)

# %%
results = {}
for case, statepoint_path in statepoints.items():
    if not statepoint_path.is_file():
        print(f"{case}: no statepoint, skipped")
        continue
    with openmc.StatePoint(statepoint_path, autolink=False) as statepoint:
        total = statepoint.get_tally(name="first_wall_total_flux")
        spectrum = statepoint.get_tally(name="first_wall_energy_flux")
        result = {"flux_per_source_cm2": float(total.mean.ravel()[0]) / wall_volume_cm3[case],
                  "std_dev_per_source_cm2": float(total.std_dev.ravel()[0]) / wall_volume_cm3[case],
                  "spectrum": spectrum.mean.ravel() / wall_volume_cm3[case],
                  "spectrum_std_dev": spectrum.std_dev.ravel() / wall_volume_cm3[case],
                  "histories": int(statepoint.n_realizations) * int(statepoint.n_particles),
                  "transport_seconds": float(statepoint.runtime["active batches"])}
    bin_sum_difference = abs(result["spectrum"].sum() - result["flux_per_source_cm2"]) / result["flux_per_source_cm2"]
    if bin_sum_difference > 1e-9:
        raise RuntimeError(f"{case}: energy bins do not add up to the total flux.")
    result["relative_std_dev"] = result["std_dev_per_source_cm2"] / result["flux_per_source_cm2"]
    results[case] = result
    print(f"{case:>9}: {result['flux_per_source_cm2']:.5e} ± {result['std_dev_per_source_cm2']:.2e} cm⁻² per source "
          f"({100 * result['relative_std_dev']:.3f}%), {result['flux_per_source_cm2'] * neutrons_per_second:.4e} n/cm²/s "
          f"at {fusion_power_MW:g} MW; bins sum to total (difference {bin_sum_difference:.1e}); "
          f"{result['histories'] / result['transport_seconds']:,.0f} histories/s")

if len(results) == 2:
    slab, dagmc = results["slab"], results["dagmc_air"]
    ratio = slab["flux_per_source_cm2"] / dagmc["flux_per_source_cm2"]
    ratio_sigma = ratio * math.hypot(slab["relative_std_dev"], dagmc["relative_std_dev"])
    significance = abs(ratio - 1) / ratio_sigma
    print(f"\nslab / DAGMC = {ratio:.4f} ± {ratio_sigma:.4f} (1σ); |ratio - 1| = {significance:.1f} σ")
    if significance > 3:
        print("The statistical uncertainty is far smaller than the difference: the difference is resolved.")
    else:
        print("The difference is within 3σ: run more histories before interpreting it.")

    with (run_directory / "first_wall_flux_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["quantity", "slab", "slab_std_dev", "dagmc_air", "dagmc_air_std_dev",
                         "ratio_slab_to_dagmc", "ratio_std_dev", "difference_in_sigma"])
        writer.writerow(["flux_per_source_cm-2", slab["flux_per_source_cm2"], slab["std_dev_per_source_cm2"],
                         dagmc["flux_per_source_cm2"], dagmc["std_dev_per_source_cm2"], ratio, ratio_sigma, significance])
        writer.writerow([f"flux_n_cm-2_s-1_at_{fusion_power_MW:g}MW",
                         slab["flux_per_source_cm2"] * neutrons_per_second,
                         slab["std_dev_per_source_cm2"] * neutrons_per_second,
                         dagmc["flux_per_source_cm2"] * neutrons_per_second,
                         dagmc["std_dev_per_source_cm2"] * neutrons_per_second, ratio, ratio_sigma, significance])
        writer.writerow(["wall_volume_cm3", slab_wall_volume_cm3, "", dagmc_wall_volume_cm3, "", "", "", ""])
        writer.writerow(["histories", slab["histories"], "", dagmc["histories"], "", "", "", ""])

    with (run_directory / "spectrum_comparison.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["energy_low_eV", "energy_high_eV", "slab_bin_flux_per_source_cm2", "slab_std_dev",
                         "dagmc_bin_flux_per_source_cm2", "dagmc_std_dev", "ratio_slab_to_dagmc"])
        for index in range(len(energy_edges_eV) - 1):
            bin_ratio = (slab["spectrum"][index] / dagmc["spectrum"][index]
                         if dagmc["spectrum"][index] > 0 else math.nan)
            writer.writerow([energy_edges_eV[index], energy_edges_eV[index + 1], slab["spectrum"][index],
                             slab["spectrum_std_dev"][index], dagmc["spectrum"][index],
                             dagmc["spectrum_std_dev"][index], bin_ratio])

    run_summary["comparison"] = {"slab_to_dagmc_ratio": ratio, "ratio_std_dev": ratio_sigma,
                                 "difference_in_sigma": significance,
                                 "flux_per_source_cm2": {case: results[case]["flux_per_source_cm2"] for case in results},
                                 "std_dev_per_source_cm2": {case: results[case]["std_dev_per_source_cm2"] for case in results}}
    run_summary["status"] = "analysis_complete"
    write_json(run_directory / "run_summary.json", run_summary)

# %% [markdown]
# ## Spectrum overlay
#
# Top: the physical spectrum at 200 MW in each model, **integrated over each
# energy bin** (not per MeV), with ±1σ bands. Bottom: slab ÷ DAGMC bin by bin
# (bins with more than 20% error in either case are left out). Look for where
# the two differ: the uncollided peak near 14 MeV (neutrons that fly straight
# from the plasma to the wall) or the lower-energy part (neutrons that bounced
# around in the blanket first).

# %%
if len(results) == 2:
    edges_MeV = energy_edges_eV[1:] / 1e6
    figure, (top, bottom) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]})
    for case, color, label in (("dagmc_air", "C0", "DAGMC (full torus), air outside"),
                               ("slab", "C3", "slab model, air outside")):
        values = results[case]["spectrum"][1:] * neutrons_per_second
        errors = results[case]["spectrum_std_dev"][1:] * neutrons_per_second
        shown = np.where(values > 0, values, np.nan)
        top.stairs(shown, edges_MeV, baseline=None, color=color, linewidth=1.6,
                   label=f"{label}: total {results[case]['flux_per_source_cm2'] * neutrons_per_second:.3e} n/cm²/s")
        top.stairs(shown + errors, edges_MeV, baseline=np.maximum(shown - errors, shown * 1e-3),
                   fill=True, color=color, alpha=0.25, linewidth=0)
    top.set_xscale("log")
    top.set_yscale("log")
    top.set_ylabel("Flux in each energy bin [n cm⁻² s⁻¹]\n(bin-integrated, not per MeV)")
    top.set_title(f"First-wall average neutron spectrum, {fusion_power_MW:g} MW, "
                  f"{ion_temperature_eV / 1e3:g} keV D–T source; slab/DAGMC = {ratio:.3f} ± {ratio_sigma:.3f}")
    top.grid(alpha=0.3, which="both")
    top.legend(frameon=False, fontsize=9)
    slab_values, dagmc_values = results["slab"]["spectrum"][1:], results["dagmc_air"]["spectrum"][1:]
    slab_rel = np.divide(results["slab"]["spectrum_std_dev"][1:], slab_values, out=np.full_like(slab_values, np.inf),
                         where=slab_values > 0)
    dagmc_rel = np.divide(results["dagmc_air"]["spectrum_std_dev"][1:], dagmc_values,
                          out=np.full_like(dagmc_values, np.inf), where=dagmc_values > 0)
    good = (slab_rel < 0.2) & (dagmc_rel < 0.2)
    bin_ratio = np.where(good, slab_values / np.where(dagmc_values > 0, dagmc_values, 1), np.nan)
    bin_ratio_sigma = bin_ratio * np.hypot(np.where(good, slab_rel, 0), np.where(good, dagmc_rel, 0))
    bottom.stairs(bin_ratio, edges_MeV, baseline=None, color="k", linewidth=1.2)
    bottom.stairs(bin_ratio + bin_ratio_sigma, edges_MeV, baseline=bin_ratio - bin_ratio_sigma,
                  fill=True, color="k", alpha=0.2, linewidth=0)
    bottom.axhline(1.0, color="gray", linewidth=0.8)
    bottom.axhline(ratio, color="C3", linestyle="--", linewidth=1, label="whole-wall ratio")
    bottom.set_xlabel("Neutron energy [MeV]")
    bottom.set_ylabel("slab / DAGMC")
    bottom.grid(alpha=0.3, which="both")
    bottom.legend(frameon=False, fontsize=9)
    figure.tight_layout()
    save_figure(figure, run_directory / "spectrum_overlay.png")
    print(f"All outputs: {run_directory}")
