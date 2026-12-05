"""Run CFS POPCON for the Custom Tokamak and save the explorer's CFS reference.

Reuses the FIRE workflow in generate_results.py: the same CFS algorithm
recipe, RADAS tables, signed power balance and JSON conventions. CFS is run
once at H98 = 1.1. The explorer shows it through "Displayed POPCON: CFS POPCON".

Run from cfs_comparison/ in the ZClass environment:
    python generate_custom_tokamak.py
"""

from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys
import time

import cfspopcon as cfs
from cfspopcon.file_io import write_dataset_to_netcdf
from cfspopcon.unit_handling import ureg
import numpy as np
import xarray as xr
import yaml

from generate_results import DENSITY, GRID_DIMS, NATIVE, TEMPERATURE, comparison_fields, json_values, magnitude, read_atomic_tables, run_case

# The explorer's own functions are used only for independent cross-checks.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import physics  # noqa: E402


HERE = Path(__file__).resolve().parent
CASE = HERE / "custom_tokamak_case" / "input.yaml"
RESULTS = HERE / "results" / "custom_tokamak"
REFERENCE = physics.CUSTOM_POINT
MU0 = 4e-7 * np.pi

# Extra native CFS variables: (variable, unit). NATIVE from the FIRE workflow
# already covers powers, energy, confinement time, beta_N, Greenwald and L-H.
EXTRA_NATIVE = {
    "loop_voltage_V": ("loop_voltage", "V"),
    "inductive_current_MA": ("inductive_plasma_current", "MA"),
    "q_star": ("q_star", "dimensionless"),
    "beta_toroidal": ("beta_toroidal", "dimensionless"),
    "greenwald_limit_20": ("greenwald_density_limit", "n20"),
    "trapped_factor": ("trapped_particle_fraction", "dimensionless"),
}

# Values saved at every grid node so any clicked point has a full table.
TABLE_FIELDS = (
    "fusion_MW", "neutron_MW", "alpha_MW", "ohmic_MW", "loss_MW", "radiation_MW", "brem_MW",
    "hydrogen_brem_MW", "synchrotron_MW", "atomic_impurity_MW", "separatrix_MW", "separatrix_native_MW",
    "aux_MW", "absorbed_MW", "launched_MW", "Q", "Q_native", "energy_MJ", "tau_s",
    "line_density_20", "central_density_20", "central_temperature_keV", "density_weighted_temperature_keV",
    "zeff", "fuel_fraction", "greenwald_fraction", "greenwald_line_fraction", "beta_N", "beta_N_harmonized",
    "lh_MW", "h_mode_margin", "bootstrap_fraction", "loop_voltage_V", "inductive_current_MA", "q_star",
    "fusion_check_ratio", "tau_check_ratio",
)
FLAGS = ("valid", "heating_surplus", "undefined_Q", "atomic_extrapolation")


def benchmark_fields(dataset, atomic_files):
    """FIRE comparison fields plus harmonized definitions and cross-checks."""
    fields = comparison_fields(dataset, atomic_files)
    for key, (variable, unit) in EXTRA_NATIVE.items():
        fields[key] = magnitude(dataset[variable], unit)

    # Harmonized Greenwald fraction: line-averaged density from the model's own
    # profile, as in the explorer. CFS's native value uses <n>_vol instead.
    fields["greenwald_line_fraction"] = fields["line_density_20"] / fields["greenwald_limit_20"]
    # Harmonized beta_N: toroidal beta from the volume-averaged thermal pressure
    # <p> = W / (1.5 V), the explorer's definition. CFS's native beta_N uses
    # total beta and n_e (T_e + T_i), which ignores fuel dilution.
    volume = magnitude(dataset["plasma_volume"], "m**3")
    pressure_Pa = fields["energy_MJ"] * 1e6 / (1.5 * volume)
    field_T = magnitude(dataset["magnetic_field_on_axis"], "T")
    minor_m = magnitude(dataset["minor_radius"], "m")
    current_MA = magnitude(dataset["plasma_current"], "MA")
    fields["beta_N_harmonized"] = 100 * (2 * MU0 * pressure_Pa / field_T**2) * minor_m * field_T / current_MA

    # Cross-check 1: integrate the explorer's Bosch-Hale reactivity over the CFS
    # fuel and ion temperature profiles with CFS's own trapezoid weights 2*rho.
    # Edge samples below the 0.2 keV fit range are set to zero (negligible).
    rho = dataset["rho"].pint.dequantify()
    fuel = magnitude(dataset["fuel_ion_density_profile"], "m**-3")
    ion_temp = magnitude(dataset["ion_temp_profile"], "keV")
    reactivity = xr.apply_ufunc(lambda t: np.nan_to_num(physics.dt_reactivity(t)), ion_temp)
    tritium = float(magnitude(dataset["heavier_fuel_species_fraction"], "dimensionless"))
    power_density = fuel**2 * tritium * (1 - tritium) * reactivity * (physics.ALPHA_MEV + physics.NEUTRON_MEV) * physics.MEV_TO_J
    fusion_check = (power_density * 2 * rho).integrate("dim_rho") * volume / 1e6
    fields["fusion_check_ratio"] = fusion_check / fields["fusion_MW"]

    # Cross-check 2: evaluate IPB98(y,2) with the explorer's coefficients at
    # the CFS inputs and CFS P_in. A ratio of one confirms the same fit.
    c = physics.IPB98
    tau_check = (
        c["coefficient"] * float(magnitude(dataset["confinement_time_scalar"], "dimensionless"))
        * current_MA**c["current"] * field_T**c["field"]
        * magnitude(dataset[DENSITY], "n19")**c["density"]
        * magnitude(dataset["major_radius"], "m")**c["radius"]
        * magnitude(dataset["inverse_aspect_ratio"], "dimensionless")**c["inverse_aspect_ratio"]
        * magnitude(dataset["areal_elongation"], "dimensionless")**c["elongation"]
        * magnitude(dataset["average_ion_mass"], "amu")**c["mass"]
        * fields["loss_MW"]**c["power"]
    )
    fields["tau_check_ratio"] = tau_check / fields["tau_s"]
    return fields


def grid_values(fields, key):
    """Write a field as [density][temperature], or one number if it is constant."""
    values = fields[key]
    if values.ndim == 0:
        return json_values(values)
    return json_values(values.broadcast_like(fields["valid"]).transpose(*GRID_DIMS))


def generate_custom_tokamak():
    started = time.time()
    config = yaml.safe_load(CASE.read_text())
    inputs, algorithm, _, _ = cfs.read_case(CASE)
    atomic_files = read_atomic_tables(config, inputs)

    print("Running CFS POPCON grid for the Custom Tokamak", flush=True)
    grid_result = run_case(inputs, algorithm)
    # Exact reference point. Length-one axes keep CFS's impurity interpolation happy.
    point_inputs = {
        **inputs,
        DENSITY: xr.DataArray([REFERENCE["density_20"] * 10], dims=GRID_DIMS[0]) * ureg.n19,
        TEMPERATURE: xr.DataArray([REFERENCE["temperature_keV"]], dims=GRID_DIMS[1]) * ureg.keV,
    }
    point_result = run_case(point_inputs, algorithm).squeeze(GRID_DIMS)
    grid = benchmark_fields(grid_result, atomic_files)
    point = benchmark_fields(point_result, atomic_files)

    # Normalized CFS profile shapes. They are the same at every grid point.
    rho = grid_result["rho"].pint.dequantify().values
    peaking = {key: float(config[key]) for key in ("electron_density_peaking", "temperature_peaking")}
    profile = {
        "rho": json_values(rho),
        "density_shape": json_values(peaking["electron_density_peaking"] * (1 - rho**2)**(peaking["electron_density_peaking"] - 1)),
        "temperature_shape": json_values(peaking["temperature_peaking"] * (1 - rho**2)**(peaking["temperature_peaking"] - 1)),
    }
    scalars = {key: float(magnitude(point_result[variable], unit)) for key, (variable, unit) in {
        "volume_m3": ("plasma_volume", "m**3"), "surface_m2": ("surface_area", "m**2"),
        "areal_elongation": ("areal_elongation", "dimensionless"),
        "separatrix_elongation": ("separatrix_elongation", "dimensionless"),
        "separatrix_triangularity": ("separatrix_triangularity", "dimensionless"),
        "elongation_psi95": ("elongation_psi95", "dimensionless"),
        "triangularity_psi95": ("triangularity_psi95", "dimensionless"),
        "minor_radius_m": ("minor_radius", "m"), "fuel_mass_amu": ("average_ion_mass", "amu"),
        "trapped_factor": ("trapped_particle_fraction", "dimensionless"),
        "greenwald_limit_20": ("greenwald_density_limit", "n20"),
    }.items()}
    scalars["cross_section_m2"] = float(point["cross_section_m2"])
    scalars["alpha_energy_fraction"] = float(point["alpha_MW"] / point["fusion_MW"])

    results = {
        "density_20": json_values(magnitude(inputs[DENSITY], "n20").values),
        "temperature_keV": json_values(magnitude(inputs[TEMPERATURE], "keV").values),
        "reference": REFERENCE, "H98": config["confinement_time_scalar"],
        "scalars": scalars, "profile": profile,
        "grid": {key: grid_values(grid, key) for key in (*TABLE_FIELDS, *FLAGS)},
        "point": {key: json_values(value) for key, value in point.items()},
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    write_dataset_to_netcdf(grid_result, RESULTS / "custom_tokamak_grid.nc")
    write_dataset_to_netcdf(point_result, RESULTS / "custom_tokamak_point.nc")
    (RESULTS / "custom_tokamak_results.json").write_text(json.dumps(results, separators=(",", ":"), allow_nan=False) + "\n")

    extrapolated = np.asarray(grid["atomic_extrapolation"])
    metadata = {
        "cfspopcon_version": version("cfspopcon"), "radas_version": version("radas"),
        "input": config,
        # Explorer Custom Tokamak inputs this CFS run represents.
        "explorer_machine": physics.CUSTOM_MACHINE,
        "defaults": {"radial_points": grid_result.sizes["dim_rho"], "trapped_enhancement_method": 3,
                     "spitzer_coulomb_logarithm": 17, "synchrotron_wall_reflectivity": 0.8},
        "units": {**{key: data[2] for key, data in NATIVE.items()}, "Q": "1", "aux_MW": "MW",
                  "separatrix_MW": "MW", "line_density_20": "10²⁰ m⁻³", "atomic_impurity_MW": "MW"},
        "atomic_data": {"files": atomic_files, "extrapolated_grid_fraction": float(extrapolated.mean())},
        "run_seconds": round(time.time() - started, 1),
        "sha256": {name: sha256((RESULTS / name).read_bytes()).hexdigest()
                   for name in ("custom_tokamak_results.json", "custom_tokamak_grid.nc", "custom_tokamak_point.nc")},
    }
    (RESULTS / "custom_tokamak_metadata.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")
    print(f"Saved Custom Tokamak CFS reference in {RESULTS} ({metadata['run_seconds']} s)")


if __name__ == "__main__":
    generate_custom_tokamak()
