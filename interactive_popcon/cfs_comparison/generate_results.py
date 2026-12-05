"""Run the official CFS FIRE case and export data for the comparison page."""

from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path

import cfspopcon as cfs
from cfspopcon.file_io import write_dataset_to_netcdf
from cfspopcon.unit_handling import ureg
import numpy as np
import xarray as xr
import yaml


HERE = Path(__file__).resolve().parent
CASE = HERE / "fire_case" / "input.yaml"
ATOMIC_CONFIG = CASE.with_name("radas.yaml")
RESULTS = HERE / "results"
REFERENCE = {"density_20": 4.4, "temperature_keV": 6.0}
# The baseline comes from input.yaml. These additional values change H98 only.
OTHER_H98 = [0.8, 1.0, 1.2]
DENSITY = "average_electron_density"
TEMPERATURE = "average_electron_temp"
GRID_DIMS = (f"dim_{DENSITY}", f"dim_{TEMPERATURE}")

# Website field: (native CFS variable, Pint output unit, displayed unit).
NATIVE = {
    "fusion_MW": ("P_fusion", "MW", "MW"),
    "neutron_MW": ("P_neutron", "MW", "MW"),
    "alpha_MW": ("P_alpha", "MW", "MW"),
    "ohmic_MW": ("P_ohmic", "MW", "MW"),
    "absorbed_MW": ("P_auxiliary_absorbed", "MW", "MW"),
    "launched_MW": ("P_auxiliary_launched", "MW", "MW"),
    "external_MW": ("P_external", "MW", "MW"),
    "Q_native": ("Q", "dimensionless", "1"),
    "energy_MJ": ("plasma_stored_energy", "MJ", "MJ"),
    "tau_s": ("energy_confinement_time", "s", "s"),
    "loss_MW": ("P_in", "MW", "MW"),
    "separatrix_native_MW": ("power_crossing_separatrix", "MW", "MW"),
    "brem_MW": ("P_rad_bremsstrahlung", "MW", "MW"),
    "hydrogen_brem_MW": ("P_rad_hydrogen_bremsstrahlung", "MW", "MW"),
    "synchrotron_MW": ("P_rad_synchrotron", "MW", "MW"),
    "radiation_MW": ("P_radiation", "MW", "MW"),
    "volume_m3": ("plasma_volume", "m**3", "m³"),
    "surface_m2": ("surface_area", "m**2", "m²"),
    "zeff": ("z_effective", "dimensionless", "1"),
    "fuel_fraction": ("dilution", "dimensionless", "1"),
    "central_temperature_keV": ("electron_temp_profile", "keV", "keV"),
    "central_density_20": ("electron_density_profile", "n20", "10²⁰ m⁻³"),
    "density_peak": ("electron_density_peaking", "dimensionless", "1"),
    "temperature_peak": ("temperature_peaking", "dimensionless", "1"),
    "ion_temperature_keV": ("average_ion_temp", "keV", "keV"),
    "beta_N": ("normalized_beta", "m * percent * T / MA", "% m T/MA"),
    "greenwald_fraction": ("greenwald_fraction", "dimensionless", "1"),
    "lh_MW": ("P_LH_thresh", "MW", "MW"),
    "h_mode_margin": ("ratio_of_P_SOL_to_P_LH", "dimensionless", "1"),
    "bootstrap_fraction": ("bootstrap_fraction", "dimensionless", "1"),
    "fuel_mass_amu": ("average_ion_mass", "amu", "u"),
}
DERIVED_UNITS = {
    "aux_MW": "MW", "separatrix_MW": "MW", "Q": "1", "cross_section_m2": "m²",
    "density_weighted_temperature_keV": "keV", "line_density_20": "10²⁰ m⁻³",
    "atomic_impurity_MW": "MW",
}
CONTOURS = ("fusion_MW", "aux_MW", "Q", "tau_s", "radiation_MW", "separatrix_MW", "loss_MW")
POINT_GRID_FIELDS = (
    "volume_m3", "cross_section_m2", "surface_m2", "energy_MJ", "brem_MW", "synchrotron_MW",
    "alpha_MW", "ohmic_MW", "absorbed_MW", "launched_MW", "Q_native",
    "zeff", "fuel_fraction", "central_density_20", "line_density_20", "central_temperature_keV",
    "density_weighted_temperature_keV", "density_peak", "temperature_peak",
    "beta_N", "greenwald_fraction", "lh_MW", "h_mode_margin",
)


def magnitude(quantity, unit):
    """Convert with CFS's Pint registry before extracting numerical values."""
    return quantity.pint.to(unit).pint.dequantify()


def run_case(inputs, algorithm):
    """CFS checks the YAML recipe and runs its algorithms in order."""
    algorithm.validate_inputs(inputs, raise_error_on_missing_inputs=True)
    return algorithm.update_dataset(xr.Dataset(inputs))


def reference_inputs(inputs):
    """Replace the scan axes with the exact reference coordinates."""
    # Keep length-one axes for CFS's impurity interpolation, which expects arrays.
    return {
        **inputs,
        DENSITY: xr.DataArray([REFERENCE["density_20"] * 10], dims=GRID_DIMS[0]) * ureg.n19,
        TEMPERATURE: xr.DataArray([REFERENCE["temperature_keV"]], dims=GRID_DIMS[1]) * ureg.keV,
    }


def comparison_fields(dataset, atomic_files):
    """Export native results and derive a few explicitly labeled comparisons."""
    fields = {}
    for key, (variable, unit, _) in NATIVE.items():
        values = magnitude(dataset[variable], unit)
        if key in ("central_temperature_keV", "central_density_20"):
            values = values.isel(dim_rho=0, drop=True)
        fields[key] = values

    # CFS clips the heating requirement at zero. Recover the signed steady
    # balance from the native powers so the zero contour marks the transition.
    fields["aux_MW"] = fields["loss_MW"] - fields["alpha_MW"] - fields["ohmic_MW"]
    fields["separatrix_MW"] = fields["loss_MW"] - fields["radiation_MW"]
    fields["valid"] = (
        np.isfinite(fields["aux_MW"]) & np.isfinite(fields["separatrix_MW"])
        & np.isfinite(fields["tau_s"]) & (fields["tau_s"] > 0) & (fields["loss_MW"] > 0)
        & (fields["separatrix_MW"] >= 0) & (fields["bootstrap_fraction"] <= 1)
        & np.isfinite(fields["fusion_MW"])
    )
    positive_aux = fields["aux_MW"] > 0
    fields["heating_surplus"] = fields["valid"] & (fields["aux_MW"] < 0)
    fields["undefined_Q"] = fields["valid"] & ~positive_aux
    fields["Q"] = fields["fusion_MW"] / fields["aux_MW"].where(fields["valid"] & positive_aux)
    radiation_scalar = magnitude(dataset["radiated_power_scalar"], "dimensionless")
    fields["atomic_impurity_MW"] = (
        fields["radiation_MW"] - radiation_scalar * (fields["hydrogen_brem_MW"] + fields["synchrotron_MW"])
    )
    fields["cross_section_m2"] = (
        np.pi * magnitude(dataset["minor_radius"], "m") ** 2 * magnitude(dataset["areal_elongation"], "dimensionless")
    )

    # Diagnostics derived from the CFS profiles. CFS does not use the chord
    # proxy or the density-weighted temperature in this recipe's power balance.
    rho = dataset["rho"].pint.dequantify()
    density = magnitude(dataset["electron_density_profile"], "n20")
    temperature = magnitude(dataset["electron_temp_profile"], "keV")
    fields["density_weighted_temperature_keV"] = (
        (2 * rho * density * temperature).integrate("dim_rho")
        / (2 * rho * density).integrate("dim_rho")
    )
    fields["line_density_20"] = density.integrate("dim_rho") / float(rho.max())

    # The RADAS interpolator can evaluate beyond its tabulation range.
    # Save that condition separately from the signed power-balance checks.
    fields["atomic_extrapolation"] = xr.zeros_like(fields["valid"])
    density_m3 = magnitude(dataset["electron_density_profile"], "m**-3")
    temperature_eV = magnitude(dataset["electron_temp_profile"], "eV")
    for table in atomic_files.values():
        n_min, n_max = table["ranges"]["electron_density"]
        t_min, t_max = table["ranges"]["electron_temp"]
        outside = (density_m3.min("dim_rho") < n_min) | (density_m3.max("dim_rho") > n_max)
        outside = outside | (temperature_eV.min("dim_rho") < t_min) | (temperature_eV.max("dim_rho") > t_max)
        fields["atomic_extrapolation"] = fields["atomic_extrapolation"] | outside
    return fields


def json_values(values):
    """Write explicit nulls for missing values, with no NaN or infinity in JSON."""
    array = np.asarray(values)
    if array.dtype.kind == "b":
        return array.tolist()
    return np.where(np.isfinite(array), array.round(7).astype(object), None).tolist()


def read_atomic_tables(config, inputs):
    """Record the checksum and tabulated ne, Te range of each RADAS table."""
    atomic_files = {}
    for species in config["intrinsic_impurity_concentration"]:
        path = Path(inputs["radas_dir"]) / "output" / f"{species.lower()}.nc"
        if not path.is_file():
            raise FileNotFoundError(
                f"Missing RADAS table {path}. Make the tables once (needs internet), from cfs_comparison/:\n"
                "  radas --config fire_case/radas.yaml --directory radas_dir --species helium --species beryllium")
        with xr.open_dataset(path) as table:
            atomic_files[path.name] = {
                "sha256": sha256(path.read_bytes()).hexdigest(),
                "radas_version": table.attrs["radas_version"],
                "ranges": {
                    coord: [float(table[coord].min()), float(table[coord].max())]
                    for coord in ("electron_density", "electron_temp")
                },
                "units": {coord: table[coord].attrs["units"] for coord in ("electron_density", "electron_temp")},
            }
    return atomic_files


def generate_results():
    # Load the same YAML twice: the plain mapping is kept as provenance, while
    # read_case attaches units and resolves the official algorithm names.
    config = yaml.safe_load(CASE.read_text())
    inputs, algorithm, _, _ = cfs.read_case(CASE)
    baseline = config["confinement_time_scalar"]
    h98_values = sorted(set([baseline, *OTHER_H98]))
    atomic_files = read_atomic_tables(config, inputs)

    density_20 = magnitude(inputs[DENSITY], "n20").values
    temperature_keV = magnitude(inputs[TEMPERATURE], "keV").values
    point_inputs = reference_inputs(inputs)
    cases = {}
    for h98 in h98_values:
        print(f"Running CFS POPCON FIRE at H98 = {h98:g}", flush=True)
        scalar = h98 * ureg.dimensionless
        grid_result = run_case({**inputs, "confinement_time_scalar": scalar}, algorithm)
        point_result = run_case({**point_inputs, "confinement_time_scalar": scalar}, algorithm).squeeze(GRID_DIMS)
        grid = comparison_fields(grid_result, atomic_files)
        point = comparison_fields(point_result, atomic_files)
        # All grids written to JSON have density rows and temperature columns.
        contours = {}
        for key in CONTOURS:
            values = grid[key].where(grid["valid"]).transpose(*GRID_DIMS)
            contours[key] = json_values(values)
        # Save the additional point-table values for grid selection. Scalars
        # such as machine volume are stored once rather than repeated.
        point_grid = {}
        for key in POINT_GRID_FIELDS:
            values = grid[key]
            if values.ndim:
                values = values.broadcast_like(grid["valid"]).transpose(*GRID_DIMS)
            point_grid[key] = json_values(values)
        cases[f"{h98:g}"] = {
            "H98": h98, "contours": contours,
            "point_grid": point_grid,
            "point": {key: json_values(values) for key, values in point.items()},
            **{key: json_values(grid[key].transpose(*GRID_DIMS))
               for key in ("valid", "heating_surplus", "undefined_Q", "atomic_extrapolation")},
        }
        if h98 == baseline:
            base_grid, base_point = grid_result, point_result

    # Use CFS's native writer for the unmasked baseline, including radial
    # profiles and the native power and gain definitions.
    RESULTS.mkdir(exist_ok=True)
    write_dataset_to_netcdf(base_grid, RESULTS / "fire_grid.nc")
    write_dataset_to_netcdf(base_point, RESULTS / "fire_point.nc")
    benchmark = {"density_20": json_values(density_20), "temperature_keV": json_values(temperature_keV),
                 "reference": REFERENCE, "default_case": f"{baseline:g}", "cases": cases}
    exported = json.dumps(benchmark, separators=(",", ":"), allow_nan=False) + "\n"
    (RESULTS / "benchmark_results.json").write_text(exported)

    metadata = {
        "cfspopcon_version": version("cfspopcon"),
        "radas_version": version("radas"),
        "dependencies": {name: version(name) for name in ("numpy", "xarray", "scipy", "pint", "pint-xarray", "netcdf4")},
        "input": config,
        "defaults": {"radial_points": base_grid.sizes["dim_rho"], "trapped_enhancement_method": 3,
                     "spitzer_coulomb_logarithm": 17},
        "geometry": {key: float(magnitude(base_point[key], "m" if key == "minor_radius" else "dimensionless"))
                     for key in ("minor_radius", "elongation_psi95", "separatrix_elongation", "separatrix_triangularity")},
        "H98_cases": h98_values,
        "reference": REFERENCE,
        "units": {**{key: data[2] for key, data in NATIVE.items()}, **DERIVED_UNITS},
        "coordinates": {"density_20": "Volume-averaged electron density in 10^20 m^-3",
                        "temperature_keV": "Volume-averaged electron temperature in keV",
                        "axis_order": list(GRID_DIMS)},
        "definitions": {
            "aux_MW": "Signed P_in - P_alpha - P_ohmic. Negative means a heating surplus.",
            "Q": "P_fusion / signed required absorbed auxiliary power when positive and valid.",
            "Q_native": "P_fusion / max(P_ohmic + P_auxiliary_launched, 1 W).",
            "loss_MW": "Confinement-derived total thermal loss (CFS P_in).",
            "separatrix_MW": "Unclipped P_in - P_radiation. CFS clips its native separatrix power at zero.",
            "brem_MW": "Standalone relativistic bremsstrahlung estimate using Zeff. The RADAS total instead combines hydrogen bremsstrahlung, synchrotron, and an impurity term containing lines and continuum.",
            "valid": "Finite signed auxiliary, separatrix, fusion and confinement time, positive total loss and confinement time, nonnegative separatrix balance, bootstrap fraction <= 1. H-mode margin is advisory.",
            "atomic_extrapolation": "At least one sampled radial density or temperature falls outside a RADAS table. This is advisory and does not mask contours.",
        },
        "atomic_data": {"config": yaml.safe_load(ATOMIC_CONFIG.read_text()), "files": atomic_files,
                        "source": "https://open.adas.ac.uk/"},
        "sources": {
            "FIRE": "https://bp-pub.pppl.gov/pub_report/2002/PPPL-3646.pdf",
            "CFS example": "https://github.com/cfs-energy/cfspopcon/tree/527ce6bd490a003a56e336dfa9a0949cd8d7ed1a/example_cases/SPARC_PRD",
            "CFS glossary": "https://cfspopcon.readthedocs.io/en/latest/doc_sources/physics_glossary.html",
            "D–T reactivity": "https://doi.org/10.1088/0029-5515/32/4/I07",
            "ITPA20": "https://doi.org/10.1088/1741-4326/abdb91",
        },
        "sha256": {name: sha256((RESULTS / name).read_bytes()).hexdigest()
                   for name in ("benchmark_results.json", "fire_grid.nc", "fire_point.nc")},
    }
    (RESULTS / "comparison_metadata.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")
    print(f"Saved FIRE benchmark in {RESULTS}")


if __name__ == "__main__":
    generate_results()
