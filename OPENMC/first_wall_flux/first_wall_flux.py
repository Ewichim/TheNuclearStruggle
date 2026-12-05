# %% [markdown]
# # Part 1c: neutron flux in the tokamak first wall
#
# **The big idea.** Fusion in the plasma makes fast neutrons. Neutrons have no
# electric charge, so the magnetic field cannot hold them. They fly straight
# out and hit the **first wall**, the tungsten skin that faces the plasma.
# This notebook counts how much neutron "traffic" goes through that wall.
#
# The quantity is the **scalar neutron flux averaged over the whole first
# wall**. Picture every neutron as a tiny car. If you add up the distance that
# all the cars drive inside a parking garage in one second and divide by the
# garage volume, you get the flux. Its unit is neutrons per cm² per second.
# Neutrons going in every direction count, including ones that bounced off
# something first. We also split the flux into energy bins to get a
# **spectrum**: how much of the traffic is fast, medium, or slow.
#
# The geometry comes from the checked CAD model in `../tokamak_dagmc/`. The
# materials are the **baseline bulk fills** shared with Part 2: tungsten first
# wall, FLiBe blanket, SS316 vacuum vessel and TF magnet, and a steel/copper
# mix for the CS and PF coils. Part 2 (in `../part_2/`) keeps this geometry,
# source, and baseline, and changes one material at a time.
#
# **How to run.** Select the **ZClass** kernel and run the cells in order. The
# transport cell follows `batches * particles_per_batch` pretend neutrons. Look
# at the parameters and the geometry picture first. Set `run_transport = False`
# to prepare the inputs and picture without running transport. Every execution
# makes a new output folder and never deletes old ones.
#
# Lengths given to OpenMC are in **cm** and energies are in **eV**
# (1 MeV = 10⁶ eV).
#
# ## Imports and file locations
#
# OpenMC builds and runs the transport model; NumPy and Matplotlib handle the
# results. The paths below find this folder and the geometry folder, whether
# you run the Python script or the notebook. Small helpers from
# `../tokamak_dagmc/` load the configuration and the geometry checks.

# %%
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import sys

import matplotlib
running_as_script = "__file__" in globals()
if running_as_script:
    # A plain script saves figures without opening windows, so it also works over SSH.
    matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np
import openmc

try:
    STUDY_DIRECTORY = Path(__file__).resolve().parent
except NameError:
    # VS Code may start the notebook kernel at the workspace root.
    STUDY_DIRECTORY = Path.cwd()
    if (STUDY_DIRECTORY / "OPENMC" / "first_wall_flux").is_dir():
        STUDY_DIRECTORY = STUDY_DIRECTORY / "OPENMC" / "first_wall_flux"
    elif (STUDY_DIRECTORY / "first_wall_flux").is_dir():
        STUDY_DIRECTORY = STUDY_DIRECTORY / "first_wall_flux"

GEOMETRY_DIRECTORY = STUDY_DIRECTORY.parent / "tokamak_dagmc"
sys.path.insert(0, str(GEOMETRY_DIRECTORY))
from workflow import (file_hash, load_config, nuclear_data_path, output_paths,
                      require_validation, write_json)


def save_figure(figure, path):
    """Save a figure, show it inline in a notebook, then free its memory."""
    figure.savefig(path, dpi=150, bbox_inches="tight")
    if not running_as_script:
        plt.show()
    plt.close(figure)


# %% [markdown]
# ## Run parameters
#
# A **history** is one pretend neutron that OpenMC follows from birth until it
# is absorbed or escapes, plus any particles it creates. Histories are grouped
# into **batches**. Comparing the batches tells OpenMC how much the answer
# wobbles, which gives the uncertainty. The total number of histories is
#
# $$N_{\mathrm{histories}} = N_{\mathrm{batches}} \times N_{\mathrm{particles\ per\ batch}}.$$
#
# The defaults give **100 × 5,000 = 500,000 histories**. At least two batches
# are needed to estimate an uncertainty; use many more for a good estimate.
#
# `threads` is the number of CPU threads. `seed` fixes the random numbers so a
# run with the same settings can be repeated. `ion_temperature_eV` is the
# **assumed** plasma ion temperature, the same everywhere in the plasma
# (10 keV = 10,000 eV). It sets how much the neutron birth energies spread out
# around 14 MeV (see "Source"). `energy_edges_eV` sets the spectrum bins: one bin
# from 0 to 10⁻⁵ eV, then 100 bins of equal width on a log scale up to 100 MeV.
#
# The number of histories controls **how precise** the averages are, not how
# much physical time passes. Doubling the histories shrinks the error bars by
# about $\sqrt{2}$.

# %%
particles_per_batch = 5000
batches = 100
threads = 2
seed = 42
run_transport = True

ion_temperature_eV = 10_000.0     # Assumed uniform plasma ion temperature [eV] (10 keV)

# One bin starting at zero, then logarithmic bins up to 100 MeV.
energy_edges_eV = np.concatenate(([0.0], np.geomspace(1e-5, 1e8, 101)))

if particles_per_batch <= 0 or batches < 2:
    raise ValueError("Use a positive particle count and at least two batches.")
if threads <= 0:
    raise ValueError("Thread count must be positive.")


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
# ## Read the checked geometry
#
# Read the geometry configuration, the CAD inspection report, and the DAGMC
# validation report. `require_validation` stops if the CAD, repaired geometry,
# or mesh file no longer match the checked model. This notebook reuses those
# files; it does not rebuild the CAD or mesh.
#
# Find the first-wall **material tag** and the **plasma cell IDs**. The tag
# tells the tally where to score, and the plasma cell IDs keep the source
# inside the plasma. The wall tag must be unique so that no other part sneaks
# into the tally.
#
# Add up the volumes enclosed by the first-wall triangle mesh to get
# `wall_volume_cm3`. We use this volume to turn the tally into a flux because
# OpenMC tracks particles through the triangle mesh, whose volume is very
# slightly different from the smooth CAD volume.

# %%
config = load_config()
geometry_paths = output_paths(config)
validation = require_validation(config, geometry_paths)
inspection = json.loads((geometry_paths["reports"] / "step_inspection.json").read_text())

for component in config["components"]:
    if component["file"] == "first_wall.step":
        wall = component
for component in inspection["components"]:
    if component["file"] == "Plamsa.step":
        plasma = component

wall_mesh = []
plasma_ids = []
for volume in validation["volume_mesh_checks"]:
    if volume["material"] == wall["tag"]:
        wall_mesh.append(volume)
    if volume["material"] == plasma["tag"]:
        plasma_ids.append(volume["id"])
if not wall_mesh or not plasma_ids:
    raise RuntimeError("The validated mesh is missing the first wall or plasma.")

wall_volume_cm3 = sum(volume["signed_volume_cm3"] for volume in wall_mesh)
if wall_volume_cm3 <= 0:
    raise RuntimeError("The first-wall mesh has a nonpositive volume.")
# A material filter would also count other components if they shared this tag.
if sum(component["tag"] == wall["tag"] for component in config["components"]) != 1:
    raise RuntimeError("The first-wall material tag must be unique to the first wall.")
print(f"First-wall mesh volume: {wall_volume_cm3:.6e} cm³ ({wall_volume_cm3 / 1e6:.3f} m³)")


# %% [markdown]
# ## Materials (baseline bulk fills, shared with Part 2)
#
# Each CAD region gets one **bulk fill**: a uniform mixture, with no internal
# layers, coolant channels, insulation, or REBCO tape. OpenMC fills each CAD
# part with the material whose name equals its tag. The assignment's choices
# come first; the rest follow the published ARC and SPARC designs.
#
# | CAD region (tag) | Bulk fill | Source |
# | --- | --- | --- |
# | First wall (`first_wall`) | Tungsten, 19.3 g/cm³ | Assignment 2b |
# | Blanket (`shielding`) | FLiBe (Li₂BeF₄), natural Li, 900 K, 1.97 g/cm³ | ARC's all-liquid FLiBe blanket at ~900 K (Sorbom et al. 2015; Kuang et al. 2018) |
# | Vacuum vessel (`vacuum_vessel`) | SS316, 8.00 g/cm³ | Assignment 2a; composition PNNL-15870 Rev. 2. (ARC uses Inconel 718; the assignment takes precedence.) |
# | TF magnet (`tf_coils`) | SS316 | Assignment 2c baseline (100% SS316) |
# | CS and PF (`cs_magnet`, `pf_coils`) | 50% SS316 + 50% Cu by volume, 8.48 g/cm³ | Stand-in for REBCO/copper cable in steel: the ARC winding pack is 45.9% Cu, 46.1% steel, 8% REBCO by area, with 316LN structure (Sorbom et al. 2015); SPARC's CS and PF are REBCO HTS coils (Creely et al. 2020) |
#
# FLiBe density: ρ = 2413 − 0.488 T kg/m³ (Janz; recommended by Romatoski &
# Hu, Ann. Nucl. Energy 109, 2017). The blanket uses 900 K cross sections and
# the Li/Be/F-in-FLiBe thermal-scattering tables (OpenMC picks the nearest
# stored table, 923 K). The solids use room-temperature (294 K) data.
#
# Papers: Sorbom et al., Fusion Eng. Des. 100, 378 (2015), arXiv:1409.3540;
# Kuang et al., Fusion Eng. Des. 137, 221 (2018), arXiv:1809.10555;
# Creely et al., J. Plasma Phys. 86, 865860502 (2020). Copies of the relevant
# figures are in `../part_2_slab_comparison/references/`.
#
# Check that the ENDF/B-VIII.1 library in `OPENMC/data/` has a data file for
# every nuclide and table before exporting the model.

# %%
cross_sections = nuclear_data_path(config)      # ENDF/B-VIII.1 copy in OPENMC/data/
openmc.config["cross_sections"] = cross_sections  # add_element() and openmc.run() use this copy

tungsten = openmc.Material(name="first_wall")
tungsten.add_element("W", 1.0)
tungsten.set_density("g/cm3", 19.3)

blanket = openmc.Material(name="shielding")
blanket.add_elements_from_formula("Li2BeF4")      # natural lithium
blanket.set_density("g/cm3", (2413.0 - 0.488 * 900.0) / 1000)
blanket.temperature = 900.0                       # [K]
for table in ("c_Li_in_FLiBe", "c_Be_in_FLiBe", "c_F_in_FLiBe"):
    blanket.add_s_alpha_beta(table)

# SS316 weight fractions from PNNL-15870 Rev. 2 ("Steel, Stainless 316").
vessel = openmc.Material(name="vacuum_vessel")
ss316_weight_fractions = {"Fe": 0.65345, "Cr": 0.17, "Ni": 0.12, "Mo": 0.025, "Mn": 0.02,
                          "Si": 0.01, "C": 0.0008, "P": 0.00045, "S": 0.0003}
for element, weight_fraction in ss316_weight_fractions.items():
    vessel.add_element(element, weight_fraction, "wo")
vessel.set_density("g/cm3", 8.00)

tf_magnet = vessel.clone()
tf_magnet.name = "tf_coils"

copper = openmc.Material(name="copper")
copper.add_element("Cu", 1.0)
copper.set_density("g/cm3", 8.96)
cs_magnet = openmc.Material.mix_materials([vessel, copper], [0.5, 0.5], "vo", name="cs_magnet")
pf_magnet = openmc.Material.mix_materials([vessel, copper], [0.5, 0.5], "vo", name="pf_coils")

materials = openmc.Materials([tungsten, blanket, vessel, tf_magnet, cs_magnet, pf_magnet])
materials.cross_sections = cross_sections       # written into materials.xml
wall_material = tungsten
for material in materials:
    print(f"{material.name:>14}: {material.get_mass_density():.3f} g/cm³")

if not Path(cross_sections).is_file():
    raise RuntimeError(f"Nuclear data not found at {cross_sections}. See the top-level README.md.")
library = openmc.data.DataLibrary.from_xml(cross_sections)
for material in materials:
    for nuclide in material.get_nuclides():
        entry = library.get_by_material(nuclide)
        if entry is None or not Path(entry["path"]).is_file():
            raise RuntimeError(f"Nuclear data are missing for {nuclide}.")
for table in ("c_Li_in_FLiBe", "c_Be_in_FLiBe", "c_F_in_FLiBe"):
    if library.get_by_material(table, data_type="thermal") is None:
        raise RuntimeError(f"Thermal-scattering table {table} is missing.")
print(f"Nuclear data found for all nuclides in {cross_sections}")


# %% [markdown]
# ## Geometry and run folder
#
# Create `outputs/first_wall_<timestamp>/` for this execution. The mesh, the
# OpenMC input files, and the transport results go in `cases/dt_10keV/`.
# Tables and figures go directly in the run folder.
#
# Copy the checked `tokamak.h5m` mesh into the case folder and make sure its
# file hash (a fingerprint of the file) matches the validation report. DAGMC
# uses these triangle surfaces for particle tracking. A box with a **vacuum
# boundary** surrounds the model: any particle that crosses it is gone for good.

# %%
stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
run_directory = STUDY_DIRECTORY / "outputs" / f"first_wall_{stamp}"
case_directory = run_directory / "cases" / f"dt_{ion_temperature_eV / 1e3:g}keV"   # e.g. dt_10keV
case_directory.mkdir(parents=True)
mesh_file = case_directory / "tokamak.h5m"
shutil.copy2(geometry_paths["dagmc"] / "tokamak.h5m", mesh_file)
if file_hash(mesh_file) != validation["h5m_sha256"]:
    raise RuntimeError("The copied mesh does not match the validated geometry.")

dagmc = openmc.DAGMCUniverse(mesh_file)
geometry = openmc.Geometry(dagmc.bounded_universe(
    bounded_type="box", boundary_type="vacuum",
    padding_distance=config["openmc"]["boundary_padding_cm"],
))


# %% [markdown]
# ## Source
#
# Assume neutrons are born **evenly throughout the plasma volume**, fly off in
# **random directions** (isotropic), and get their energies from a **thermal
# D–T birth spectrum**.
#
# **Why the energies spread out.** If the D and T nuclei were standing still,
# every neutron would get exactly 14.05 MeV. In a 10 keV plasma the ions are
# moving very fast. A neutron from a pair moving *towards* the direction it
# flies gets a little extra energy, and one from a pair moving *away* gets a
# little less, like a ball thrown forwards or backwards from a moving car. So
# the birth energies form a bell curve (a Gaussian) around 14 MeV. A hotter
# plasma gives a wider bell; the width grows roughly like $\sqrt{T_i}$.
#
# `openmc.stats.fusion_neutron_spectrum(ion_temp=..., reactants="DT")` builds
# this bell curve from the fits of Ballabio et al. (Nucl. Fusion 38, 1723,
# 1998). Two details matter:
#
# - `ion_temp` is in **eV**, so 10 keV is written `10_000.0`.
# - The default reaction is **D–D** (2.5 MeV neutrons), so `"DT"` must be given.
#
# At 10 keV the mean is about **14.08 MeV** and the standard deviation about
# **0.24 MeV** (full width at half maximum ≈ 0.56 MeV). The 10 keV temperature
# is an assumption for the whole plasma; a real plasma is hotter in the centre.
# The cell checks the mean is near 14 MeV, which catches a D–D mix-up.
#
# How the even spreading works: OpenMC first picks random points in a cylinder
# that encloses the plasma. Up and down ($z$) and around ($\varphi$) are picked
# evenly. The radius is picked with probability proportional to $r$, because a
# thin ring far from the axis holds more volume than one near it
# ($dV = r\,dr\,d\varphi\,dz$). Then OpenMC **throws away** any point that is not
# inside the real plasma cells and picks again. What is left is spread evenly
# through the D-shaped plasma ring. The cylinder is only a sampling helper; it
# is not part of the geometry.

# %%
lower = np.array(plasma["bbox_mm"]["min"]) * config["units"]["imported_to_cm"]
upper = np.array(plasma["bbox_mm"]["max"]) * config["units"]["imported_to_cm"]
center = (lower + upper) / 2
radius_cm = max(upper[0] - lower[0], upper[1] - lower[1]) / 2
space = openmc.stats.CylindricalIndependent(
    # Cylindrical volume contains r*dr, so uniform volume needs p(r) proportional to r.
    r=openmc.stats.PowerLaw(0.0, radius_cm, 1.0),
    phi=openmc.stats.Uniform(0.0, 2 * math.pi),
    z=openmc.stats.Uniform(lower[2], upper[2]),
    origin=(center[0], center[1], 0.0),
)
# Thermal D-T birth spectrum: a Gaussian with mean and width set by the ion temperature [eV].
source_energy = openmc.stats.fusion_neutron_spectrum(
    ion_temp=ion_temperature_eV,
    reactants="DT",
)
if not 13.5e6 < source_energy.mean_value < 14.5e6:
    raise RuntimeError("The birth spectrum should be centred near 14 MeV for D-T; check reactants.")
print(f"Birth spectrum at {ion_temperature_eV / 1e3:g} keV: mean {source_energy.mean_value / 1e6:.4f} MeV, "
      f"standard deviation {source_energy.std_dev / 1e6:.4f} MeV")

# These objects identify existing DAGMC volumes; they do not add physical cells.
source_domains = [openmc.Cell(cell_id=cell_id) for cell_id in plasma_ids]
source = openmc.IndependentSource(
    space=space, angle=openmc.stats.Isotropic(),
    energy=source_energy,
    constraints={"domains": source_domains, "rejection_strategy": "resample"},
)
# Unit weight: every answer is "per source neutron". The physical rate is applied later.
source.strength = 1.0


# %% [markdown]
# ### Look at the birth energy spectrum
#
# A quick check that the source does what we think. The bars are 200,000
# energies drawn from `source_energy` by OpenMC's own sampler; the line is the
# Gaussian it should follow. The dashed line is 14.05 MeV, the energy for ions
# at rest. The peak sits a little above it because moving ions add a bit of
# energy on average. The shaded band is ±1 standard deviation.

# %%
sampled_energies_eV, sample_weights = source_energy.sample(200_000, seed=seed)
mean_MeV = source_energy.mean_value / 1e6
sigma_MeV = source_energy.std_dev / 1e6
energy_grid_MeV = np.linspace(mean_MeV - 5 * sigma_MeV, mean_MeV + 5 * sigma_MeV, 400)
gaussian_per_MeV = np.exp(-0.5 * ((energy_grid_MeV - mean_MeV) / sigma_MeV) ** 2) / (sigma_MeV * math.sqrt(2 * math.pi))
print(f"Sampled: mean {sampled_energies_eV.mean() / 1e6:.4f} MeV, "
      f"standard deviation {sampled_energies_eV.std() / 1e6:.4f} MeV")

figure, axis = plt.subplots(figsize=(8, 5))
axis.hist(sampled_energies_eV / 1e6, bins=80, density=True, color="C0", alpha=0.5,
          label="200,000 energies sampled by OpenMC")
axis.plot(energy_grid_MeV, gaussian_per_MeV, color="C0", linewidth=2, label="Gaussian (Ballabio fit)")
axis.axvspan(mean_MeV - sigma_MeV, mean_MeV + sigma_MeV, color="C0", alpha=0.12,
             label=f"±1σ = ±{sigma_MeV:.3f} MeV")
axis.axvline(14.05, color="black", linestyle="--", label="14.05 MeV (ions at rest)")
axis.axvline(mean_MeV, color="C3", label=f"mean = {mean_MeV:.3f} MeV")
axis.set_xlabel("Neutron birth energy [MeV]")
axis.set_ylabel("Probability per MeV")
axis.set_title(f"D–T neutron birth spectrum at an assumed ion temperature of {ion_temperature_eV / 1e3:g} keV")
axis.legend(frameon=False, fontsize=9)
axis.grid(alpha=0.3)
figure.tight_layout()
save_figure(figure, run_directory / "source_energy_spectrum.png")


# %% [markdown]
# ## Settings and tallies
#
# This is a **fixed-source** calculation: every history starts from the plasma
# source above. Only neutrons are followed here (no photons), because Part 1c
# asks only for neutron flux. OpenMC saves the tallies to a **statepoint** file
# after the last batch, and stops if any particle gets lost in the geometry.
#
# A **tally** is OpenMC's counter. Both tallies here use the **track-length
# estimator**: every time a neutron travels a distance $\ell$ inside the wall,
# OpenMC adds $\ell$ to the counter. The material filter limits the counting to
# the tungsten wall, and the particle filter limits it to neutrons.
#
# - `first_wall_total_flux` counts the whole wall in one bin.
# - `first_wall_energy_flux` counts the same thing, sorted into energy bins.
#
# Keeping a separate total tally gives the whole-wall uncertainty directly.
# The raw tally is **path length summed over the wall volume, per source
# neutron**, in cm per source neutron. The analysis divides it by the wall volume.

# %%
settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.source = source
settings.particles = particles_per_batch
settings.batches = batches
settings.seed = seed
# Use the stored data temperature closest to each material's (900 K blanket -> 923 K FLiBe tables).
settings.temperature = {"method": "nearest", "tolerance": 30.0}
# Lost particles can indicate a geometry problem.
settings.max_lost_particles = 1
settings.rel_max_lost_particles = 1e-9
settings.output = {"path": str(case_directory), "summary": True, "tallies": False}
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


# %% [markdown]
# ## Export the model and look at the setup
#
# Combine the geometry, materials, settings, and tallies into an OpenMC model
# and write its XML input files. `run_summary.json` records the run settings,
# the geometry fingerprint, and the source assumptions. Copies of this script
# and the geometry configuration are saved with the run.
#
# The setup figure reuses the OpenMC slice pictures already made for this exact
# mesh (their file hash is checked). It is a vertical cut through the machine
# (the $x$–$z$ plane at $y = 0$), drawn with real cm axes:
#
# - **Left:** the whole machine. The dashed box is the vacuum boundary, where
#   escaping particles are thrown away. The light grey region outside the vessel
#   is empty space (void).
# - **Right:** a close-up. The **cyan plasma** is where neutrons are born. The
#   **light grey gap** between the plasma and wall is empty. The **red first
#   wall** (3 cm of tungsten) is the tally region.
#
# Check this picture before running transport. This cell only prepares the
# model; the next cell runs it.

# %%
model = openmc.Model(geometry, materials, settings, openmc.Tallies([total_flux, spectrum]))
model.export_to_xml(case_directory)

metadata = {
    "status": "prepared", "particles_per_batch": particles_per_batch,
    "batches": batches, "source_histories": batches * particles_per_batch,
    "threads": threads, "seed": seed, "openmc_version": openmc.__version__,
    "python_executable": sys.executable, "h5m_sha256": validation["h5m_sha256"],
    "first_wall_tag": wall["tag"], "first_wall_material_id": wall_material.id,
    "first_wall_cell_ids": [volume["id"] for volume in wall_mesh],
    "first_wall_mesh_volume_cm3": wall_volume_cm3,
    "plasma_cell_ids": plasma_ids, "proposal_radius_cm": radius_cm,
    "proposal_z_cm": [float(lower[2]), float(upper[2])],
    "source_energy_distribution": "openmc.stats.fusion_neutron_spectrum, reactants DT (Ballabio 1998 Gaussian)",
    "ion_temperature_eV": ion_temperature_eV, "ion_temperature_note": "assumed uniform ion temperature",
    "source_energy_mean_eV": source_energy.mean_value, "source_energy_std_dev_eV": source_energy.std_dev,
    "source_isotropic": True, "source_weight": 1.0,
    "fusion_power_MW": fusion_power_MW, "energy_per_reaction_MeV": energy_per_reaction_MeV,
    "neutrons_per_second": neutrons_per_second, "cross_sections": cross_sections,
    "materials": "Baseline bulk fills shared with Part 2: W first wall 19.3 g/cm3; FLiBe blanket, natural Li, "
                 "900 K, FLiBe thermal scattering; SS316 vessel and TF (PNNL-15870); 50/50 SS316+Cu CS and PF",
    "geometry_debug": False, "case_directory": str(case_directory),
    "normalization": "track-length tally / first-wall mesh volume, per source neutron; "
                     "multiplied by neutrons_per_second for n/cm^2/s",
    "assumptions": "Uniform plasma emissivity; isotropic neutrons with a thermal D-T Gaussian "
                   "birth spectrum at one assumed ion temperature; "
                   "uniform bulk-fill materials; coarse CAD surface mesh.",
}
write_json(run_directory / "run_summary.json", metadata)
shutil.copy2(GEOMETRY_DIRECTORY / "config.yaml", run_directory / "geometry_config.yaml")
shutil.copy2(STUDY_DIRECTORY / "first_wall_flux.py", run_directory / "first_wall_flux.py")
for name in ("dagmc_validation.json", "topology_repair.json"):
    shutil.copy2(geometry_paths["reports"] / name, run_directory / name)

plot_report = json.loads((geometry_paths["reports"] / "openmc_plots.json").read_text())
if plot_report.get("h5m_sha256") != validation["h5m_sha256"]:
    raise RuntimeError("Regenerate the geometry plots for the current mesh first.")
saved_plots = {}
for plot in openmc.Plots.from_xml(geometry_paths["plots"] / "plots.xml"):
    saved_plots[plot.filename] = plot

# The vacuum boundary box is the mesh bounding box plus the padding.
box_lower = np.array(validation["bounding_box_cm"][0]) - config["openmc"]["boundary_padding_cm"]
box_upper = np.array(validation["bounding_box_cm"][1]) + config["openmc"]["boundary_padding_cm"]
color_for_tag = {component["tag"]: component["color"] for component in config["components"]}
legend_labels = {
    "Vacuum": "Plasma (void; neutrons are born here)",
    "first_wall": "First wall: tungsten (tally region)",
    "shielding": "Blanket: FLiBe, natural Li, 900 K",
    "vacuum_vessel": "Vacuum vessel: SS316",
    "tf_coils": "TF magnet: SS316",
    "pf_coils": "PF magnets: 50/50 SS316+Cu",
    "cs_magnet": "CS magnet: 50/50 SS316+Cu",
}

figure, axes = plt.subplots(1, 2, figsize=(17, 7.5))
for axis, plot_name in zip(axes, ("tokamak_xz_raw", "poloidal_zoom_raw")):
    plot = saved_plots[plot_name]
    image = mpimg.imread(geometry_paths["plots"] / f"{plot_name}.png")
    # Raw OpenMC slice: horizontal axis is x, vertical axis is z, both in cm.
    extent = (plot.origin[0] - plot.width[0] / 2, plot.origin[0] + plot.width[0] / 2,
              plot.origin[2] - plot.width[1] / 2, plot.origin[2] + plot.width[1] / 2)
    axis.imshow(image, extent=extent, interpolation="nearest")
    axis.set_xlabel("x = major radius R on the right half [cm]")
    axis.set_ylabel("z [cm]")

full_view, zoom_view = axes
full_view.add_patch(Rectangle((box_lower[0], box_lower[2]), box_upper[0] - box_lower[0],
                              box_upper[2] - box_lower[2], fill=False, linestyle="--",
                              edgecolor="black", linewidth=1.2))
full_view.set_xlim(box_lower[0] - 30, box_upper[0] + 30)
full_view.set_ylim(box_lower[2] - 30, box_upper[2] + 30)
full_view.set_title("Whole machine, vertical cut at y = 0")
# Label positions only; radii come from the equatorial layer table in geometry_report.md.
full_view.annotate("vacuum boundary\n(particles leaving here are lost)", (box_upper[0], -300),
                   xytext=(380, -440), fontsize=9, arrowprops={"arrowstyle": "->"})
full_view.annotate("void outside the vessel", (535, 0), xytext=(450, 330), fontsize=9,
                   arrowprops={"arrowstyle": "->"})
full_view.annotate("zoomed area", (325, 90), xytext=(120, 440), fontsize=9,
                   arrowprops={"arrowstyle": "->"})
full_view.add_patch(Rectangle((215, -90), 220, 180, fill=False, edgecolor="black", linewidth=1))

zoom_view.set_title("Close-up: plasma, empty gap, and first wall")
zoom_view.annotate("plasma:\nneutrons born here", (297, 0), xytext=(270, 50), fontsize=10,
                   ha="center", arrowprops={"arrowstyle": "->"})
zoom_view.annotate("empty gap (void)\nbetween plasma\nand wall", (367, 0), xytext=(355, -70),
                   fontsize=10, ha="center", arrowprops={"arrowstyle": "->"})
zoom_view.annotate("first wall,\noutboard side\n(3 cm W)", (394, 10), xytext=(415, 55), fontsize=10,
                   ha="center", arrowprops={"arrowstyle": "->"})
zoom_view.annotate("first wall,\ninboard side", (239.6, -40), xytext=(228, -78), fontsize=10,
                   arrowprops={"arrowstyle": "->"})

handles = [Patch(color=color_for_tag[tag], label=label) for tag, label in legend_labels.items()]
handles.append(Patch(color="#f2f2f2", label="Void (empty space)"))
figure.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9)
figure.suptitle(f"Part 1c setup: isotropic D–T neutrons (mean {source_energy.mean_value / 1e6:.2f} MeV, "
                f"{ion_temperature_eV / 1e3:g} keV ions) from the plasma; flux tallied in the red first wall")
figure.tight_layout(rect=(0, 0.12, 1, 0.96))
save_figure(figure, run_directory / "setup.png")

print(f"Inputs and setup plot: {run_directory}")
print(f"Transport: {batches} batches × {particles_per_batch:,} = {batches * particles_per_batch:,} source histories.")


# %% [markdown]
# ## Run neutron transport
#
# With `run_transport = True`, `openmc.run()` follows the chosen number of
# histories. `output=False` hides OpenMC's batch-by-batch log; an OpenMC error
# still stops the cell with its message. How long it takes
# depends on the number of histories, the geometry, the materials, and the
# computer. Keep the notebook kernel running until it finishes.
#
# The final **statepoint** file, `cases/dt_10keV/statepoint.<batches>.h5`
# (`statepoint.100.h5` for the defaults), holds the tally results. The analysis
# cells read it. With `run_transport = False`, this cell and the analysis skip.

# %%
statepoint_path = None
if run_transport:
    metadata["status"] = "running"
    write_json(run_directory / "run_summary.json", metadata)
    openmc.run(cwd=case_directory, threads=threads, output=False)
    statepoint_path = case_directory / f"statepoint.{batches}.h5"
    metadata.update(status="completed", completed_batches=batches,
                    completed_source_histories=batches * particles_per_batch,
                    statepoint=str(statepoint_path))
    write_json(run_directory / "run_summary.json", metadata)


# %% [markdown]
# ## Read the flux and energy spectrum
#
# **Step 1: per source neutron.** The raw tally $T_{\mathrm{wall}}$ is the total
# neutron path length inside the wall per source neutron [cm]. Divide by the
# wall volume $V_{\mathrm{wall}}$ [cm³] to get the average flux per source neutron:
#
# $$\overline{\phi}_{\mathrm{per\ source}} = \frac{T_{\mathrm{wall}}}{V_{\mathrm{wall}}}
# \qquad [\mathrm{cm}^{-2}\ \mathrm{per\ source\ neutron}].$$
#
# **Step 2: physical units.** Multiply by the neutron rate $S$ from the fusion
# power to get neutrons per cm² per second:
#
# $$\overline{\phi} = S\,\overline{\phi}_{\mathrm{per\ source}}
# \qquad [\mathrm{n\ cm^{-2}\ s^{-1}}].$$
#
# The standard deviations get exactly the same two factors. The error bars are
# **one standard deviation (1σ) of the estimated mean**. They describe only the
# Monte Carlo wobble, not uncertainty in the materials, source shape, or geometry.
#
# Each spectrum value is the flux **inside one energy bin** (integrated over
# that bin). So the bin values should add up to the whole-wall total, which is
# checked below. Don't add bin uncertainties together, because neighbouring
# bins are correlated; use the separate total tally's uncertainty instead.

# %%
if statepoint_path is not None:
    with openmc.StatePoint(statepoint_path, autolink=False) as statepoint:
        if statepoint.n_realizations < 2:
            raise RuntimeError("At least two tally realizations are needed for uncertainty estimates.")
        total = statepoint.get_tally(name="first_wall_total_flux")
        spectrum = statepoint.get_tally(name="first_wall_energy_flux")
        mean = float(total.mean.ravel()[0]) / wall_volume_cm3
        deviation = float(total.std_dev.ravel()[0]) / wall_volume_cm3
        spectrum_mean = spectrum.mean.ravel() / wall_volume_cm3
        spectrum_deviation = spectrum.std_dev.ravel() / wall_volume_cm3
        bins = spectrum.find_filter(openmc.EnergyFilter).bins
        realizations = int(statepoint.n_realizations)

    # Every bit of path length lands in exactly one energy bin, so the bins must add up to the total.
    bin_sum_difference = abs(float(spectrum_mean.sum()) - mean) / mean
    if bin_sum_difference > 1e-9:
        raise RuntimeError("The energy-bin fluxes do not sum to the total first-wall flux.")
    print(f"Check: energy-bin means sum to the whole-wall mean (relative difference {bin_sum_difference:.1e}).")

    result = {
        "first_wall_volume_cm3": wall_volume_cm3,
        "flux_per_source_cm2": mean, "std_dev_per_source_cm2": deviation,
        "relative_std_dev": deviation / mean if mean > 0 else None,
        "fusion_power_MW": fusion_power_MW, "neutrons_per_second": neutrons_per_second,
        "flux_n_cm2_s": mean * neutrons_per_second,
        "std_dev_n_cm2_s": deviation * neutrons_per_second,
        "source_histories": batches * particles_per_batch,
        "tally_realizations": realizations, "uncertainty": "one standard deviation of the mean",
    }
    write_json(run_directory / "first_wall_flux.json", result)
    with (run_directory / "first_wall_flux.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(result))
        writer.writeheader()
        writer.writerow(result)
    with (run_directory / "energy_spectrum.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["energy_low_eV", "energy_high_eV",
                         "bin_flux_per_source_cm2", "std_dev_per_source_cm2",
                         "bin_flux_n_cm2_s", "std_dev_n_cm2_s"])
        for limits, flux, error in zip(bins, spectrum_mean, spectrum_deviation):
            writer.writerow([limits[0], limits[1], flux, error,
                             flux * neutrons_per_second, error * neutrons_per_second])


# %% [markdown]
# ## Plot and save the results
#
# The plot shows the **physical** spectrum at the chosen fusion power, in
# n cm⁻² s⁻¹. Each step is the flux **integrated over one energy bin**; it is
# *not* divided by the bin width, so it is not "flux per MeV". Because all the
# bins have the same width on a log scale, the shape is the same as a "flux per
# unit lethargy" plot, which is the usual way to show fusion spectra. The shaded
# band is ±1σ. The bin starting at zero energy is in the CSV but not on the log plot.
#
# What to look for:
#
# - a tall spike near **14 MeV**: neutrons that reached the wall without
#   bouncing off anything (uncollided neutrons). The birth spread
#   (σ ≈ 0.24 MeV at 10 keV) is much narrower than one energy bin here (the
#   bin around 14 MeV runs from about 12.3 to 16.6 MeV), so the spike looks the
#   same as it would for a single 14.1 MeV energy;
# - a broad region below it: neutrons that bounced around in the blanket and
#   came back to the wall with less energy;
# - a few very slow (thermal) neutrons near 0.01–0.1 eV.
#
# Find these outputs directly in the run folder:
#
# | File | Contents |
# | --- | --- |
# | `setup.png` | Geometry views of the source and tally regions. |
# | `source_energy_spectrum.png` | Neutron birth energy spectrum used by the source. |
# | `first_wall_flux.csv` and `.json` | Whole-wall flux per source neutron and in n/cm²/s, with 1σ. |
# | `energy_spectrum.csv` | Bin edges and bin-integrated flux, per source and in n/cm²/s, with 1σ. |
# | `energy_spectrum.png` | Physical spectrum with a ±1σ band. |
# | `run_summary.json` | Run settings, history count, source rate, and final result. |
#
# The whole-wall average hides local hot spots. More histories shrink the
# Monte Carlo error but cannot fix the coarse surface mesh or the uniform
# bulk-fill materials.

# %%
if statepoint_path is not None:
    positive = bins[:, 0] > 0
    edges_MeV = np.append(bins[positive, 0], bins[-1, 1]) / 1e6
    physical_flux = spectrum_mean[positive] * neutrons_per_second
    physical_error = spectrum_deviation[positive] * neutrons_per_second
    shown_flux = np.where(physical_flux > 0, physical_flux, np.nan)
    band_lower = np.maximum(shown_flux - physical_error, shown_flux * 1e-3)

    figure, axis = plt.subplots(figsize=(10, 6))
    axis.stairs(shown_flux, edges_MeV, baseline=None, color="C0", linewidth=2,
                label="First-wall average flux")
    axis.stairs(shown_flux + physical_error, edges_MeV, baseline=band_lower, fill=True,
                color="C0", alpha=0.25, linewidth=0, label="±1σ")
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlabel("Neutron energy [MeV]")
    axis.set_ylabel("Flux in each energy bin [n cm⁻² s⁻¹]\n(bin-integrated, not per MeV)")
    axis.set_title(f"First-wall neutron spectrum at {fusion_power_MW:g} MW D–T fusion power")
    axis.grid(True, which="both", alpha=0.25)
    axis.legend(frameon=False)
    figure.text(0.5, -0.02, f"Total: {mean * neutrons_per_second:.4g} ± {deviation * neutrons_per_second:.2g} "
                f"n/cm²/s (1σ); {batches * particles_per_batch:,} histories; 100 equal log-width bins",
                ha="center", fontsize=9)
    save_figure(figure, run_directory / "energy_spectrum.png")

    metadata["first_wall_flux"] = result
    metadata["analysis_status"] = "completed"
    write_json(run_directory / "run_summary.json", metadata)
    print(f"First-wall average flux: {mean:.6g} ± {deviation:.2g} cm^-2 per source neutron (1σ).")
    print(f"At {fusion_power_MW:g} MW ({neutrons_per_second:.4g} n/s): "
          f"{mean * neutrons_per_second:.6g} ± {deviation * neutrons_per_second:.2g} n/cm^2/s.")
    print(f"Results: {run_directory}")
