"""FIRE comparison page: explorer Basic vs Advanced, plus the saved CFS POPCON run."""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np

import physics


BENCHMARK_DIR = Path(__file__).resolve().parent / "cfs_comparison" / "results"

POINT_FIELDS = {
    "energy_MJ": ("thermal_energy_J", 1e-6),
    "loss_MW": ("loss_W", 1e-6),
    "brem_MW": ("bremsstrahlung_W", 1e-6),
    "radiation_MW": ("bremsstrahlung_W", 1e-6),
    "separatrix_MW": ("separatrix_W", 1e-6),
    "fusion_MW": ("fusion_W", 1e-6),
    "alpha_MW": ("alpha_W", 1e-6),
    "ohmic_MW": ("ohmic_W", 1e-6),
    "aux_MW": ("auxiliary_W", 1e-6),
    "tau_s": ("confinement_time_s", 1),
    "Q": ("Q", 1),
    "h_mode_margin": ("h_mode_margin", 1),
    "lh_MW": ("lh_threshold_W", 1e-6),
    "beta_N": ("beta_N", 1),
    "greenwald_fraction": ("greenwald_fraction", 1),
    "central_density_20": ("central_density_m3", 1e-20),
    "line_density_20": ("line_density_m3", 1e-20),
    "central_temperature_keV": ("central_temperature_keV", 1),
    "density_weighted_temperature_keV": ("density_weighted_temperature_keV", 1),
}

CONTOUR_FIELDS = {
    "aux_MW": {"label": "Required auxiliary heating", "unit": "MW", "levels": [0, 10, 20, 30], "default": 20},
    "fusion_MW": {"label": "Fusion power", "unit": "MW", "levels": [50, 100, 150, 200], "default": 150},
    "Q": {"label": "Gain (fusion / required absorbed auxiliary)", "unit": "", "levels": [2, 5, 10, 20], "default": 5},
    "tau_s": {"label": "Energy confinement time", "unit": "s", "levels": [0.5, 1, 1.5], "default": 1},
    "radiation_MW": {"label": "Total core radiation", "unit": "MW", "levels": [2, 5, 10, 20], "default": 10},
    "separatrix_MW": {"label": "Separatrix power", "unit": "MW", "levels": [10, 20, 30, 40], "default": 20},
    "loss_MW": {"label": "Total thermal loss", "unit": "MW", "levels": [20, 40, 60, 80], "default": 40},
}

# Historical values are shown for context alongside the three calculated models.
POINT_ROWS = [
    ("Plasma volume", "volume_m3", "m³", ""),
    ("Poloidal cross-sectional area", "cross_section_m2", "m²", "2.06"),
    ("Plasma surface area", "surface_m2", "m²", ""),
    ("Stored thermal energy", "energy_MJ", "MJ", "34.5"),
    ("Total thermal loss", "loss_MW", "MW", ""),
    ("Bremsstrahlung estimate", "brem_MW", "MW", "9.6 (§4)"),
    ("Total core radiation", "radiation_MW", "MW", ""),
    ("Synchrotron", "synchrotron_MW", "MW", ""),
    ("Separatrix power (unclipped)", "separatrix_MW", "MW", ""),
    ("Fusion power", "fusion_MW", "MW", "150"),
    ("Alpha heating", "alpha_MW", "MW", "30 (§4)"),
    ("Ohmic heating", "ohmic_MW", "MW", "1.5 (§4)"),
    ("Auxiliary heating requirement (signed)", "aux_MW", "MW", "≈12.5 (§4)"),
    ("Absorbed auxiliary heating (≥ 0)", "absorbed_MW", "MW", ""),
    ("Launched auxiliary heating (≥ 0)", "launched_MW", "MW", ""),
    ("Energy confinement time", "tau_s", "s", "1.00"),
    ("Gain (fusion / required absorbed auxiliary)", "Q", "1", ""),
    ("Native fusion gain", "Q_native", "1", "10 (Table 1), 12 (§4)"),
    ("Effective charge", "zeff", "1", "1.4"),
    ("Fuel fraction (D + T) / electrons", "fuel_fraction", "1", ""),
    ("Central electron density", "central_density_20", "10²⁰ m⁻³", ""),
    ("Central-chord electron density", "line_density_20", "10²⁰ m⁻³", ""),
    ("Central electron temperature", "central_temperature_keV", "keV", "12 (post-sawtooth)"),
    ("Density-weighted electron temperature", "density_weighted_temperature_keV", "keV", ""),
    ("Electron density peaking", "density_peak", "1", "1.2"),
    ("Electron temperature peaking", "temperature_peak", "1", "2 (post-sawtooth)"),
    ("Normalized beta (native)", "beta_N", "% m T/MA", "1.6"),
    ("Greenwald fraction (native)", "greenwald_fraction", "1", "0.65"),
    ("L–H threshold power", "lh_MW", "MW", ""),
    ("H-mode power margin (native)", "h_mode_margin", "1", ""),
]


@lru_cache(maxsize=1)
def load_benchmark():
    """Saved CFS FIRE results from cfs_comparison/generate_results.py, or (None, None)."""
    results_file = BENCHMARK_DIR / "benchmark_results.json"
    metadata_file = BENCHMARK_DIR / "comparison_metadata.json"
    if not results_file.exists() or not metadata_file.exists():
        return None, None
    return json.loads(results_file.read_text()), json.loads(metadata_file.read_text())


def compare_point(config, density_20, temperature_keV):
    """Use the explorer's exact point calculation and display units."""
    point = physics.calculate_point(config["machine"], density_20, temperature_keV, config)
    values = {key: point["fields"][field] * factor for key, (field, factor) in POINT_FIELDS.items()}
    values.update({key: point["geometry"][key] for key in
                   ("volume_m3", "cross_section_m2", "surface_m2", "areal_elongation")})
    values.update({key: point["intermediate"][key] for key in ("zeff", "fuel_fraction", "density_peak", "temperature_peak")})
    values.update(Q_native=values["Q"], absorbed_MW=np.maximum(0, values["aux_MW"]),
                  launched_MW=np.maximum(0, values["aux_MW"]),
                  undefined_Q=point["fields"]["undefined_Q"])
    return values


@lru_cache(maxsize=1)
def build_comparison():
    """Evaluate the same presets and model choices exposed in the explorer."""
    grid = {**physics.FIRE_GRID, "density_points": 76, "temperature_points": 37}
    reference = physics.FIRE_POINT
    cases, configurations = {}, {}
    for mode, defaults in (("basic", physics.BASIC_MODELS), ("advanced", physics.ADVANCED_MODELS)):
        config = physics.validate_fire_config(mode, physics.FIRE_MACHINE, defaults, physics.CONSTRAINT_DEFAULTS)
        configurations[mode] = config
        result = physics.calculate_grid(config["machine"], grid, config)
        point = compare_point(config, reference["density_20"], reference["temperature_keV"])
        contours = {}
        for key in CONTOUR_FIELDS:
            field, factor = POINT_FIELDS[key]
            contours[key] = result["fields"][field] * factor
        cases[mode] = {
            "label": mode.capitalize(),
            "volume_m3": point["volume_m3"],
            "point": point,
            "contours": contours,
        }

    return {
        "configurations": configurations,
        "reference": reference,
        "contour_fields": CONTOUR_FIELDS,
        "density_20": result["density_20"].round(6),
        "temperature_keV": result["temperature_keV"].round(6),
        "cases": cases,
    }
