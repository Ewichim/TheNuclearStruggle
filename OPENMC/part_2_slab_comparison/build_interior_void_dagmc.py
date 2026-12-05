# %% [markdown]
# # Comparison DAGMC geometry with a separate interior void
#
# **Why this exists.** In the validated `tokamak.h5m`, everything that is not a
# CAD solid belongs to one DAGMC "implicit complement" cell (cell 36). That one
# cell is both the empty gap between the plasma and the first wall *and* the
# space outside the vacuum vessel. If we filled cell 36 with air, we would also
# put air inside the vessel, which is wrong.
#
# So this script makes a **separate comparison copy** of the geometry with one
# extra solid: the **interior void**, the space inside the first wall that is
# not plasma. It is tagged `void`, so OpenMC leaves it empty. Only the
# implicit complement (now outside the vessel) will get air.
#
# **How the new solid is made without moving any CAD surface.** The first wall
# is a hollow shell with an inner and an outer surface. The interior void is
# bounded by the wall's *inner* surface on the outside and the plasma surface on
# the inside. We build it from those two existing shells, flipped to face the
# other way. No Boolean cut is used. This is the same shared-shell method that
# `../tokamak_dagmc/repair_step.py` used for the blanket.
#
# **Run this with the CAD environment** (CadQuery, Gmsh, cad_to_dagmc are only
# installed there):
#
# ```bash
# cd OPENMC/part_2_slab_comparison
# conda activate ../tokamak_dagmc/.conda-env
# python build_interior_void_dagmc.py
# ```
#
# The original STEP files, the repaired BREP, and the validated `tokamak.h5m`
# are only read. The new file is written to `geometry/` and is never
# overwritten; delete or rename it yourself to rebuild.

# %%
import contextlib
import json
from pathlib import Path
import subprocess
import sys
import time

import cadquery as cq
import cad_to_dagmc
from cad_to_dagmc import CadToDagmc
from cad_to_dagmc.core import imprint_assembly
import numpy as np
from OCP.BRep import BRep_Builder
from OCP.TopoDS import TopoDS_Solid

STUDY_DIRECTORY = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
GEOMETRY_DIRECTORY = STUDY_DIRECTORY.parent / "tokamak_dagmc"
sys.path.insert(0, str(GEOMETRY_DIRECTORY))
from mesh_checks import check_volume_mesh, fix_faceting_tag, read_mesh
from workflow import file_hash, load_config, output_paths, require_validation, write_json

config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
mesh_sizes = config["mesh"]["profiles"][config["mesh"]["profile"]]
mm_to_cm = config["units"]["imported_to_cm"]

output_directory = STUDY_DIRECTORY / "geometry"
output_directory.mkdir(exist_ok=True)
h5m_path = output_directory / "tokamak_interior_void.h5m"
report_path = output_directory / "interior_void_dagmc.json"
if h5m_path.exists():
    raise SystemExit(f"{h5m_path} already exists. Rename or delete it to rebuild.")

interior_void_tag = "void"   # OpenMC treats DAGMC material "void" as empty space

# %% [markdown]
# ## Load the verified repaired CAD and make the interior void solid
#
# CAD units here are millimetres (see `units` in `../tokamak_dagmc/config.yaml`). The
# volume checks compare the new solid with the wall cavity and the plasma.

# %%
repair = json.loads((geometry_paths["reports"] / "topology_repair.json").read_text())
# The report stores the absolute path from the computer that made it, so look
# for the repaired file in this repository's tokamak_dagmc/outputs/repaired/.
assembly_path = geometry_paths["root"] / "repaired" / Path(repair["assembly_path"]).name
if file_hash(assembly_path) != repair["assembly_sha256"]:
    raise RuntimeError("The repaired BREP changed after it was verified.")
repaired = cq.Shape.importBrep(str(assembly_path))
solids = repaired.Solids()
tags = [item["tag"] for item in repair["solids"]]
if len(solids) != len(tags):
    raise RuntimeError("The repaired BREP and its manifest have different solid counts.")

wall = solids[tags.index("first_wall")]
plasma = solids[tags.index("Vacuum")]
if len(wall.Shells()) != 2 or len(plasma.Shells()) != 1:
    raise RuntimeError("Expected a hollow first wall (2 shells) and a single plasma shell.")

# The inner wall shell is the smaller one.
wall_shells = sorted(wall.Shells(), key=lambda shell: shell.BoundingBox().DiagonalLength)
wall_inner_shell = wall_shells[0]
plasma_shell = plasma.Shells()[0]

builder = BRep_Builder()
cavity_shape = TopoDS_Solid()
builder.MakeSolid(cavity_shape)
builder.Add(cavity_shape, wall_inner_shell.wrapped.Reversed())
cavity = cq.Solid(cavity_shape)          # everything inside the wall: plasma + gap

void_shape = TopoDS_Solid()
builder.MakeSolid(void_shape)
# Flip both shells: the void lies outside the plasma and inside the wall's inner surface.
builder.Add(void_shape, wall_inner_shell.wrapped.Reversed())
builder.Add(void_shape, plasma_shell.wrapped.Reversed())
interior_void = cq.Solid(void_shape)

cavity_volume_mm3 = cavity.Volume()
plasma_volume_mm3 = plasma.Volume()
void_volume_mm3 = interior_void.Volume()
volume_mismatch = abs(void_volume_mm3 - (cavity_volume_mm3 - plasma_volume_mm3)) / void_volume_mm3
print(f"Cavity {cavity_volume_mm3 * 1e-9:.4f} m³, plasma {plasma_volume_mm3 * 1e-9:.4f} m³, "
      f"interior void {void_volume_mm3 * 1e-9:.4f} m³ (mismatch {volume_mismatch:.1e})")
if not interior_void.isValid() or void_volume_mm3 <= 0 or volume_mismatch > 1e-8:
    raise RuntimeError("The interior void solid is invalid or has the wrong volume.")

# Point checks (mm): (R, z) at y = 0 on the outboard side, from the equatorial layer table.
point_checks = {
    "gap between plasma and inboard wall (R=246 cm)": ((2460.0, 0.0, 0.0), True),
    "gap between plasma and outboard wall (R=367 cm)": ((3670.0, 0.0, 0.0), True),
    "plasma (R=297 cm)": ((2970.0, 0.0, 0.0), False),
    "first wall (R=394 cm)": ((3943.0, 0.0, 0.0), False),
    "blanket (R=450 cm)": ((4500.0, 0.0, 0.0), False),
    "outside the vessel (R=530 cm)": ((5300.0, 0.0, 0.0), False),
    "gap on the other side (x=-367 cm)": ((-3670.0, 0.0, 0.0), True),
    "gap off the y=0 plane (y=367 cm)": ((0.0, 3670.0, 0.0), True),
}
point_results = {}
for label, (point, expected_inside) in point_checks.items():
    inside = interior_void.isInside(cq.Vector(*point))
    point_results[label] = {"point_mm": point, "inside_void": inside, "expected": expected_inside}
    print(f"  {label}: inside void = {inside}")
    if inside != expected_inside:
        raise RuntimeError(f"Point check failed: {label}")

# %% [markdown]
# ## Imprint and mesh with the same settings as the validated geometry
#
# The 35 original solids keep their order and tags, so DAGMC volumes 1–35 are
# the same parts as before. The interior void becomes volume 36 and the
# implicit complement becomes cell 37. The mesh profile and the 3 cm
# first-wall surface size are read from `../tokamak_dagmc/config.yaml`.

# %%
all_solids = solids + [interior_void]
all_tags = tags + [interior_void_tag]
assembly = cq.Assembly()
for number, solid in enumerate(all_solids):
    assembly.add(solid, name=str(number))
imprinted, origins = imprint_assembly(assembly, threads=config["mesh"]["threads"], glue="partial")
if not imprinted.isValid() or len(imprinted.Solids()) != len(all_solids):
    raise RuntimeError("Imprinting produced invalid topology or changed the solid count.")
if any(len(names) != 1 for names in origins.values()):
    raise RuntimeError("Imprinting mixed input volumes; the interior void overlaps another solid.")
print(f"Imprint check passed: {len(all_solids)} solids, each from one input body.")

converter = CadToDagmc()
# Scale the whole compound at once so shared surfaces stay shared.
compound = cq.Compound.makeCompound(all_solids).scale(mm_to_cm)
converter.add_cadquery_object(compound, material_tags=all_tags)
start = time.time()
log_path = output_directory / "interior_void_conversion.log"
with log_path.open("w") as stream, contextlib.redirect_stdout(stream), contextlib.redirect_stderr(stream):
    converter.export_dagmc_h5m_file(
        filename=str(h5m_path), meshing_backend="gmsh", h5m_backend="h5py",
        imprint="partial", imprint_threads=config["mesh"]["threads"],
        threads=config["mesh"]["threads"], method="file", mesh_algorithm=6,
        min_mesh_size=mesh_sizes["min_cm"], max_mesh_size=mesh_sizes["max_cm"],
        set_size={"first_wall": mesh_sizes["first_wall_cm"]},
    )
faceting_estimate_cm = fix_faceting_tag(h5m_path)
print(f"Meshed in {time.time() - start:.0f} s: {h5m_path}")

# %% [markdown]
# ## Check the new mesh
#
# - every volume is closed (each triangle edge shared by exactly two triangles);
# - no zero-area triangles;
# - each mesh volume is within 2% of its CAD solid;
# - volumes 1–35 match the validated `tokamak.h5m` (same parts, same meshing);
# - the DAGMC `check_watertight` tool passes.

# %%
coordinates, triangles, volumes, senses = read_mesh(h5m_path)
reference_volumes = {item["id"]: item for item in validation["volume_mesh_checks"]}
volume_checks = []
for volume in sorted(volumes, key=lambda item: item["id"]):
    check = check_volume_mesh(coordinates, volume)
    cad_volume_cm3 = all_solids[volume["id"] - 1].Volume() * mm_to_cm ** 3
    check["cad_volume_cm3"] = cad_volume_cm3
    check["mesh_to_cad_relative_difference"] = check["signed_volume_cm3"] / cad_volume_cm3 - 1
    if volume["id"] in reference_volumes:
        old = reference_volumes[volume["id"]]
        check["validated_h5m_material"] = old["material"]
        check["relative_difference_from_validated_h5m"] = check["signed_volume_cm3"] / old["signed_volume_cm3"] - 1
    volume_checks.append(check)
    if (check["nonmanifold_or_open_edges"] or check["degenerate_triangles"]
            or abs(check["mesh_to_cad_relative_difference"]) > 0.02):
        raise RuntimeError(f"Mesh check failed for volume {volume['id']}: {check}")
    if volume["id"] in reference_volumes and check["validated_h5m_material"] != volume["material"]:
        raise RuntimeError(f"Volume {volume['id']} changed material tag.")

void_check = volume_checks[-1]
print(f"{len(volume_checks)} volumes closed. Interior void: mesh {void_check['signed_volume_cm3']:.4e} cm³, "
      f"CAD {void_check['cad_volume_cm3']:.4e} cm³ ({100 * void_check['mesh_to_cad_relative_difference']:+.2f}%)")
largest_change = max(abs(check.get("relative_difference_from_validated_h5m", 0.0)) for check in volume_checks)
print(f"Largest change of volumes 1–35 from the validated mesh: {100 * largest_change:.3f}%")

completed = subprocess.run(["check_watertight", str(h5m_path)], capture_output=True, text=True, timeout=300)
(output_directory / "interior_void_watertight.log").write_text(completed.stdout + completed.stderr)
# A sealed model prints "0/... (0%) unsealed surfaces" and "... unsealed volumes".
watertight_text = completed.stdout + completed.stderr
watertight_passed = (completed.returncode == 0 and " (0%) unsealed surfaces" in watertight_text
                     and " (0%) unsealed volumes" in watertight_text)
print("check_watertight:", [line for line in watertight_text.splitlines() if "unsealed" in line or "unmatched" in line])
if not watertight_passed:
    raise RuntimeError("check_watertight found leaks; see interior_void_watertight.log.")

write_json(report_path, {
    "purpose": "Validated tokamak geometry plus one explicit interior-void volume, so the implicit complement "
               "is only the space outside the vessel.",
    "h5m": str(h5m_path), "h5m_sha256": file_hash(h5m_path),
    "built_from": {"repaired_brep": str(assembly_path), "repaired_brep_sha256": repair["assembly_sha256"],
                   "validated_h5m_sha256": validation["h5m_sha256"]},
    "cad_to_dagmc_version": cad_to_dagmc.__version__, "mesh_profile": config["mesh"]["profile"],
    "mesh_sizes_cm": mesh_sizes, "faceting_estimate_cm": faceting_estimate_cm,
    "interior_void_tag": interior_void_tag, "interior_void_volume_id": len(all_solids),
    "implicit_complement_cell_id": len(all_solids) + 1,
    "cad_volumes_m3": {"cavity_inside_wall": cavity_volume_mm3 * 1e-9, "plasma": plasma_volume_mm3 * 1e-9,
                       "interior_void": void_volume_mm3 * 1e-9},
    "point_checks": point_results, "volume_checks": volume_checks,
    "largest_relative_change_from_validated_h5m": largest_change,
    "check_watertight_passed": watertight_passed, "check_watertight_returncode": completed.returncode,
    "check_watertight_last_lines": completed.stdout.strip().splitlines()[-6:],
})
print(f"Report: {report_path}")
