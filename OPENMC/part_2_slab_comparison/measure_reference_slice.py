# %% [markdown]
# # Measure the reference tokamak slice (y = 0)
#
# Before building a simplified slab model we need numbers for it: where the
# plasma is, how big the first-wall cavity is, how much blanket there is, how
# thick the vessel and magnets are. This script measures them from the
# **validated DAGMC geometry's own cross-section picture**,
# `../tokamak_dagmc/outputs/plots/tokamak_xz_raw.png`.
#
# That picture is an OpenMC slice plot through y = 0 that colors every pixel
# by the cell it lands in. `plots.xml` tells us the picture's centre, width and
# pixel count, so every pixel can be turned into centimetres:
#
# $$x = x_0 - \tfrac{W_x}{2} + (i + \tfrac12)\,\Delta x, \qquad
#   z = z_0 + \tfrac{W_z}{2} - (j + \tfrac12)\,\Delta z, \qquad
#   \Delta x = W_x / N_x,\ \Delta z = W_z / N_z .$$
#
# (Row 0 of an image is at the top, so $z$ decreases with the row number.)
#
# A pixel here is about 1.1 cm wide and 0.77 cm tall, so thin layers such as the
# 3 cm first wall are only ~3 pixels thick. We therefore **check** the pixel
# measurements against two exact sources:
#
# - the 2 mm radial scan at z = 0 in `step_inspection.json` (from the CAD), and
# - the validated mesh volumes in `dagmc_validation.json`, using Pappus's rule
#   for a ring: volume $= 2\pi \bar R \times$ (cross-section area), where
#   $\bar R$ is the area's mean radius.
#
# Output: `geometry/reference_slice.json` (all measurements) and
# `geometry/reference_slice_check.png`. The simplified plasma and cavity
# outlines it prints were copied into the parameters of `slab_comparison.py`.
# Run with `conda activate ZClass`.

# %%
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

import contourpy
import matplotlib
if "__file__" in globals():
    matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np
import openmc
from scipy import ndimage

STUDY_DIRECTORY = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
GEOMETRY_DIRECTORY = STUDY_DIRECTORY.parent / "tokamak_dagmc"
sys.path.insert(0, str(GEOMETRY_DIRECTORY))
from workflow import load_config, output_paths, require_validation

config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
inspection = json.loads((geometry_paths["reports"] / "step_inspection.json").read_text())
interior_void_report = json.loads((STUDY_DIRECTORY / "geometry" / "interior_void_dagmc.json").read_text())
output_directory = STUDY_DIRECTORY / "geometry"

outline_tolerance_cm = 1.0      # Douglas–Peucker simplification tolerance for the outlines
first_wall_thickness_cm = 3.0   # from the geometry report (238.2–241.2 and 392.8–395.8 cm)

# DAGMC material tag -> short name used below
short_name = {"shielding": "blanket", "first_wall": "wall", "Vacuum": "plasma", "vacuum_vessel": "vessel",
              "tf_coils": "tf", "pf_coils": "pf", "cs_magnet": "cs"}

# %% [markdown]
# ## Read the picture and label every pixel
#
# `plots.xml` gives each DAGMC cell's color. Cell 36 (the implicit complement)
# and the surrounding bounding-box cell are drawn light grey: that is empty space.

# %%
plot_element = None
for element in ET.parse(geometry_paths["plots"] / "plots.xml").getroot():
    if element.get("filename") == "tokamak_xz_raw":
        plot_element = element
origin = [float(value) for value in plot_element.find("origin").text.split()]
width_x_cm, width_z_cm = [float(value) for value in plot_element.find("width").text.split()]
pixels_x, pixels_z = [int(value) for value in plot_element.find("pixels").text.split()]
dx_cm = width_x_cm / pixels_x
dz_cm = width_z_cm / pixels_z
x_edges = origin[0] - width_x_cm / 2 + np.arange(pixels_x + 1) * dx_cm
z_edges = origin[2] + width_z_cm / 2 - np.arange(pixels_z + 1) * dz_cm
x_centres = (x_edges[:-1] + x_edges[1:]) / 2
z_centres = (z_edges[:-1] + z_edges[1:]) / 2
print(f"Picture: {pixels_x} × {pixels_z} pixels over {width_x_cm:.2f} × {width_z_cm:.2f} cm "
      f"-> one pixel = {dx_cm:.4f} cm (x) × {dz_cm:.4f} cm (z)")

material_of_cell = {volume["id"]: volume["material"] for volume in validation["volume_mesh_checks"]}
color_to_name = {}
for color in plot_element.findall("color"):
    rgb = tuple(int(value) for value in color.get("rgb").split())
    cell_id = int(color.get("id"))
    name = short_name.get(material_of_cell.get(cell_id), "void")
    if color_to_name.get(rgb, name) != name:
        raise RuntimeError("Two different components share one plot color.")
    color_to_name[rgb] = name

image = (mpimg.imread(geometry_paths["plots"] / "tokamak_xz_raw.png")[:, :, :3] * 255).round().astype(int)
if image.shape[:2] != (pixels_z, pixels_x):
    raise RuntimeError("The PNG size does not match plots.xml.")
component_names = ["plasma", "wall", "blanket", "vessel", "tf", "cs", "pf", "void"]
masks = {}
for name in component_names:
    masks[name] = np.zeros((pixels_z, pixels_x), dtype=bool)
for rgb, name in color_to_name.items():
    masks[name] |= np.all(image == rgb, axis=2)
labelled = sum(mask.sum() for mask in masks.values())
if labelled != pixels_x * pixels_z:
    raise RuntimeError(f"{pixels_x * pixels_z - labelled} pixels have an unknown color.")
pixel_area_cm2 = dx_cm * dz_cm
side_masks = {"left": (x_centres < 0)[None, :], "right": (x_centres > 0)[None, :]}

# %% [markdown]
# ## Areas per side and Pappus volume check
#
# For each half (left x < 0, right x > 0) we count pixels of each component.
# Revolving a half-slice around the z axis should give back the 3D volume,
# except for the TF magnet: it is 18 separate coils, and the y = 0 slice cuts
# through one coil on each side, so it is not a full ring.

# %%
dagmc_volume_cm3 = {}
for volume in validation["volume_mesh_checks"]:
    name = short_name[volume["material"]]
    dagmc_volume_cm3[name] = dagmc_volume_cm3.get(name, 0.0) + volume["signed_volume_cm3"]

areas_cm2 = {"left": {}, "right": {}}
pappus = {}
for side, side_mask in side_masks.items():
    for name in component_names:
        mask = masks[name] & side_mask
        areas_cm2[side][name] = float(mask.sum() * pixel_area_cm2)
        if name in dagmc_volume_cm3 and name != "tf" and mask.any():
            mean_radius = float((np.abs(x_centres)[None, :] * mask).sum() / mask.sum())
            volume = 2 * math.pi * mean_radius * areas_cm2[side][name]
            pappus[f"{side}_{name}"] = {"mean_radius_cm": mean_radius,
                                        "pixel_volume_cm3": volume,
                                        "dagmc_volume_cm3": dagmc_volume_cm3[name],
                                        "relative_difference": volume / dagmc_volume_cm3[name] - 1}
print(f"{'component':>10} {'left m²':>9} {'right m²':>9} {'Pappus vs DAGMC (right)':>24}")
for name in component_names:
    check = pappus.get(f"right_{name}")
    text = f"{100 * check['relative_difference']:+.1f}%" if check else ""
    print(f"{name:>10} {areas_cm2['left'][name] / 1e4:9.3f} {areas_cm2['right'][name] / 1e4:9.3f} {text:>24}")
print("The 3 cm wall and vessel are only ~3 pixels thick, so their pixel areas are a few % off;"
      " the model uses the report thickness instead.")

# %% [markdown]
# ## Boxes, layer thicknesses, open paths, and the centre
#
# Each separate piece (one CS block, one PF coil, ...) gets a bounding box
# [x_min, x_max, z_min, z_max] in cm, measured to pixel edges.

# %%
def piece_boxes(mask):
    labels, count = ndimage.label(mask)
    boxes = []
    for rows, columns in ndimage.find_objects(labels):
        boxes.append([float(x_edges[columns.start]), float(x_edges[columns.stop]),
                      float(z_edges[rows.stop]), float(z_edges[rows.start])])
    return sorted(boxes, key=lambda box: (box[2], box[0]))


def runs_along(values, mask_line):
    """Start and end coordinates of each run of True pixels along one row or column."""
    runs = []
    index = np.where(mask_line)[0]
    for run in np.split(index, np.where(np.diff(index) > 1)[0] + 1):
        if len(run):
            runs.append([float(values[run[0]]), float(values[run[-1] + 1])])
    return runs


boxes = {}
for side, side_mask in side_masks.items():
    boxes[side] = {}
    for name in ["plasma", "wall", "blanket", "vessel", "tf", "cs", "pf"]:
        boxes[side][name] = piece_boxes(masks[name] & side_mask)

midplane_row = int(np.argmin(np.abs(z_centres)))
right_columns = x_centres > 0
layers = {
    "tf_runs_at_z0_cm": runs_along(x_edges, masks["tf"][midplane_row] & right_columns),
    "vessel_runs_at_z0_cm": runs_along(x_edges, masks["vessel"][midplane_row] & right_columns),
}
# TF top: the column where the TF reaches highest; vessel top: column at R = 350 cm.
tf_top_column = int(np.argmax(np.where(masks["tf"].any(axis=0) & right_columns,
                                       -np.argmax(masks["tf"], axis=0), -10**6)))
layers["tf_top_column_R_cm"] = float(x_centres[tf_top_column])
layers["tf_runs_in_top_column_z_cm"] = [sorted(run) for run in runs_along(z_edges, masks["tf"][:, tf_top_column])]
vessel_column = int(np.argmin(np.abs(x_centres - 350.0)))
layers["vessel_runs_at_R350_z_cm"] = [sorted(run) for run in runs_along(z_edges, masks["vessel"][:, vessel_column])]

# Empty-space regions: which ones are enclosed, and which reach the edge of the picture.
void_labels, void_count = ndimage.label(masks["void"])
void_regions = []
for number in range(1, void_count + 1):
    region = void_labels == number
    touches_edge = bool(region[0].any() or region[-1].any() or region[:, 0].any() or region[:, -1].any())
    columns = np.where(region.any(axis=0))[0]
    void_regions.append({"area_m2": float(region.sum() * pixel_area_cm2 / 1e4), "reaches_picture_edge": touches_edge,
                         "x_range_cm": [float(x_edges[columns[0]]), float(x_edges[columns[-1] + 1])],
                         "crosses_x0": bool((x_centres[columns] < 0).any() and (x_centres[columns] > 0).any())})
centre_columns = [int(np.searchsorted(x_centres, 0.0)) - 1, int(np.searchsorted(x_centres, 0.0))]
centre_classes = sorted({name for name in component_names for column in centre_columns
                         if masks[name][:, column].any()})
print("Pieces per side (right):", {name: len(boxes["right"][name]) for name in boxes["right"]})
print("TF at z = 0 (right):", layers["tf_runs_at_z0_cm"], "| TF top column R =",
      round(layers["tf_top_column_R_cm"], 1), "z runs:", layers["tf_runs_in_top_column_z_cm"])
print("Vessel at z = 0 (right):", layers["vessel_runs_at_z0_cm"], "| at R = 350:", layers["vessel_runs_at_R350_z_cm"])
print(f"Empty-space regions: {void_count}")
for region in void_regions:
    print(f"   {region['area_m2']:7.2f} m², x {region['x_range_cm'][0]:7.1f} to {region['x_range_cm'][1]:7.1f} cm, "
          f"reaches edge: {region['reaches_picture_edge']}, crosses x = 0: {region['crosses_x0']}")
print("Components in the two pixel columns next to x = 0:", centre_classes)

# %% [markdown]
# ## Compare the z = 0 layer edges with the exact CAD scan
#
# The CAD inspection scanned outwards along z = 0 in 2 mm steps and recorded
# where each part starts. We find the same edges in the picture (right half).

# %%
file_to_name = {component["file"]: short_name[component["tag"]] for component in config["components"]}
exact_edges = []
for transition in inspection["equatorial_radial_transitions_2mm_grid"]:
    inside = [file_to_name[item.split(":")[0]] for item in transition["inside"]]
    exact_edges.append((transition["from_radius_mm"] / 10, inside))
midplane_names = []
for column in np.where(right_columns)[0]:
    midplane_names.append(next(name for name in component_names if masks[name][midplane_row, column]))
pixel_edges = []
right_x_edges = x_edges[:-1][right_columns]
for index in range(1, len(midplane_names)):
    if midplane_names[index] != midplane_names[index - 1]:
        pixel_edges.append((float(right_x_edges[index]), midplane_names[index]))
edge_comparison = []
for radius_cm, inside in exact_edges[1:]:
    # At a shared face the 2 mm scan briefly sees both parts; skip those duplicate rows.
    if len(inside) > 1:
        continue
    name = inside[0] if inside else "void"
    candidates = [edge for edge in pixel_edges if edge[1] == name]
    if candidates:
        nearest = min(candidates, key=lambda edge: abs(edge[0] - radius_cm))
        edge_comparison.append({"exact_R_cm": radius_cm, "starts": name, "pixel_R_cm": nearest[0],
                                "difference_cm": nearest[0] - radius_cm})
print(f"{'exact R':>8} {'pixel R':>8} {'diff':>6}  starts")
for row in edge_comparison:
    print(f"{row['exact_R_cm']:8.1f} {row['pixel_R_cm']:8.1f} {row['difference_cm']:+6.1f}  {row['starts']}")
largest_edge_difference = max(abs(row["difference_cm"]) for row in edge_comparison)
print(f"Largest difference: {largest_edge_difference:.2f} cm (pixel width {dx_cm:.2f} cm)")

# %% [markdown]
# ## Plasma and first-wall cavity outlines
#
# The **cavity** is everything inside the first wall: the plasma plus the empty
# gap around it. We trace the edge of each shape with `contourpy`, then thin
# the traced points with the Douglas–Peucker rule: drop points that lie within
# `outline_tolerance_cm` of the straight line between their neighbours. This
# removes the pixel staircase and leaves an outline short enough to edit.
#
# Checks: the left outline (mirrored) should match the right one; the plasma
# outline revolved by Pappus should give the DAGMC plasma volume; the cavity
# should give the CAD cavity volume; and a 3 cm outward offset of the cavity
# (the tungsten wall) should give the DAGMC first-wall volume.

# %%
def polygon_area_and_mean_radius(points):
    x, z = points[:, 0], points[:, 1]
    x_next, z_next = np.roll(x, -1), np.roll(z, -1)
    cross = x * z_next - x_next * z
    signed_area = cross.sum() / 2
    mean_x = ((x + x_next) * cross).sum() / (6 * signed_area)
    return abs(signed_area), abs(mean_x)


def simplify(points, tolerance):
    """Douglas–Peucker on an open chain of points; the two ends are always kept."""
    keep = np.zeros(len(points), dtype=bool)
    keep[0] = keep[-1] = True
    pending = [(0, len(points) - 1)]
    while pending:
        first, last = pending.pop()
        if last <= first + 1:
            continue
        start, end = points[first], points[last]
        direction = end - start
        middle = points[first + 1:last]
        distance = np.abs(direction[0] * (middle[:, 1] - start[1]) - direction[1] * (middle[:, 0] - start[0]))
        distance = distance / np.hypot(direction[0], direction[1])
        worst = int(np.argmax(distance))
        if distance[worst] > tolerance:
            keep[first + 1 + worst] = True
            pending.append((first, first + 1 + worst))
            pending.append((first + 1 + worst, last))
    return points[keep]


def traced_outline(mask):
    lines = contourpy.contour_generator(x_centres, z_centres, mask.astype(float)).lines(0.5)
    loop = max(lines, key=len)[:-1]   # longest closed line; drop the repeated end point
    # Split the loop at its lowest and highest points so both are kept, then simplify each half.
    bottom, top = int(np.argmin(loop[:, 1])), int(np.argmax(loop[:, 1]))
    loop = np.roll(loop, -bottom, axis=0)
    top = (top - bottom) % len(loop)
    first_half = simplify(loop[:top + 1], outline_tolerance_cm)
    second_half = simplify(np.vstack([loop[top:], loop[:1]]), outline_tolerance_cm)
    return np.vstack([first_half[:-1], second_half[:-1]]), loop


def distance_to_outline(points, outline):
    starts, ends = outline, np.roll(outline, -1, axis=0)
    distances = []
    for point in points:
        segment = ends - starts
        t = np.clip(((point - starts) * segment).sum(axis=1) / (segment ** 2).sum(axis=1), 0, 1)
        nearest = starts + t[:, None] * segment
        distances.append(np.min(np.hypot(*(nearest - point).T)))
    return np.array(distances)


cavity_labels, _ = ndimage.label(masks["void"] | masks["plasma"])
outlines = {}
outline_checks = {}
for side, sign in (("right", 1), ("left", -1)):
    plasma_mask = masks["plasma"] & side_masks[side]
    centre_row = midplane_row
    centre_column = int(np.argmin(np.abs(x_centres - sign * 297.0)))   # inside the plasma
    cavity_mask = (cavity_labels == cavity_labels[centre_row, centre_column]) & side_masks[side]
    outlines[side] = {}
    for name, mask in (("plasma", plasma_mask), ("cavity", cavity_mask)):
        simple, full = traced_outline(mask)
        outlines[side][name] = simple * [sign, 1]    # store as (R, z), R = |x|
        area_full, _ = polygon_area_and_mean_radius(full)
        area_simple, mean_radius = polygon_area_and_mean_radius(outlines[side][name])
        outline_checks[f"{side}_{name}"] = {"points": len(simple), "area_m2": area_simple / 1e4,
                                            "area_change_from_simplifying": area_simple / area_full - 1,
                                            "pappus_volume_m3": 2 * math.pi * mean_radius * area_simple / 1e6}

for name in ("plasma", "cavity"):
    difference = distance_to_outline(outlines["left"][name], outlines["right"][name])
    outline_checks[f"{name}_left_vs_right"] = {"max_cm": float(difference.max()), "mean_cm": float(difference.mean())}

plasma_volume_dagmc = dagmc_volume_cm3["plasma"] / 1e6
cavity_volume_cad = interior_void_report["cad_volumes_m3"]["cavity_inside_wall"]
cavity_polygon = openmc.model.Polygon(outlines["right"]["cavity"], basis="xz")
wall_outer = cavity_polygon.offset(first_wall_thickness_cm)
outer_area, outer_radius = polygon_area_and_mean_radius(wall_outer.points)
inner_area, inner_radius = polygon_area_and_mean_radius(cavity_polygon.points)
wall_volume_offset = 2 * math.pi * (outer_area * outer_radius - inner_area * inner_radius) / 1e6
outline_checks["plasma_pappus_vs_dagmc"] = outline_checks["right_plasma"]["pappus_volume_m3"] / plasma_volume_dagmc - 1
outline_checks["cavity_pappus_vs_cad"] = outline_checks["right_cavity"]["pappus_volume_m3"] / cavity_volume_cad - 1
outline_checks["wall_offset_pappus_vs_dagmc"] = wall_volume_offset / (dagmc_volume_cm3["wall"] / 1e6) - 1
for key, value in outline_checks.items():
    print(f"  {key}: {value}")
for name, limit in (("plasma_pappus_vs_dagmc", 0.01), ("cavity_pappus_vs_cad", 0.01),
                    ("wall_offset_pappus_vs_dagmc", 0.02)):
    if abs(outline_checks[name]) > limit:
        raise RuntimeError(f"Outline check {name} is outside {100 * limit:.0f}%.")

print("\nPaste-ready outlines (R, z) in cm, right half; the left half is the mirror image:")
for name in ("plasma", "cavity"):
    points = np.round(outlines["right"][name], 1)
    print(f"{name}_outline_Rz_cm = [")
    for start in range(0, len(points), 5):
        print("    " + " ".join(f"({R:.1f}, {z:.1f})," for R, z in points[start:start + 5]))
    print("]")

# %% [markdown]
# ## Save the measurements and a check picture

# %%
measurements = {
    "picture": {"file": str(geometry_paths["plots"] / "tokamak_xz_raw.png"), "origin_cm": origin,
                "width_cm": [width_x_cm, width_z_cm], "pixels": [pixels_x, pixels_z],
                "pixel_size_cm": [dx_cm, dz_cm]},
    "areas_m2": {side: {name: value / 1e4 for name, value in values.items()} for side, values in areas_cm2.items()},
    "pappus_checks": pappus, "boxes_cm": boxes, "layers": layers,
    "void_regions": void_regions, "components_next_to_x0": centre_classes,
    "equatorial_edge_comparison": edge_comparison, "largest_equatorial_edge_difference_cm": largest_edge_difference,
    "outline_tolerance_cm": outline_tolerance_cm,
    "outlines_Rz_cm": {side: {name: points.tolist() for name, points in values.items()}
                       for side, values in outlines.items()},
    "outline_checks": outline_checks,
    "dagmc_volumes_cm3": dagmc_volume_cm3,
    "first_wall_volume_cm3": dagmc_volume_cm3["wall"],
}
(output_directory / "reference_slice.json").write_text(json.dumps(measurements, indent=2) + "\n")

figure, axes = plt.subplots(1, 2, figsize=(15, 7))
for axis, limits in zip(axes, [(-660, 660, -470, 470), (225, 410, -225, 225)]):
    axis.imshow(image, extent=(x_edges[0], x_edges[-1], z_edges[-1], z_edges[0]), interpolation="nearest")
    for side, sign in (("right", 1), ("left", -1)):
        for name, style in (("plasma", "b.-"), ("cavity", "k.-")):
            points = outlines[side][name] * [sign, 1]
            closed = np.vstack([points, points[:1]])
            axis.plot(closed[:, 0], closed[:, 1], style, linewidth=0.8, markersize=2)
    closed = np.vstack([wall_outer.points, wall_outer.points[:1]])
    axis.plot(closed[:, 0], closed[:, 1], "m-", linewidth=0.8, label="cavity + 3 cm wall (offset)")
    axis.set_xlim(limits[0], limits[1])
    axis.set_ylim(limits[2], limits[3])
    axis.set_aspect("equal")
    axis.set_xlabel("x [cm]")
    axis.set_ylabel("z [cm]")
axes[0].set_title("Reference slice (y = 0) with traced outlines")
axes[1].set_title("Right half: plasma (blue), cavity (black), wall offset (magenta)")
axes[1].legend(loc="lower right", fontsize=8)
figure.tight_layout()
figure.savefig(output_directory / "reference_slice_check.png", dpi=130)
if "__file__" not in globals():
    plt.show()
plt.close(figure)
print(f"Saved {output_directory / 'reference_slice.json'}")
