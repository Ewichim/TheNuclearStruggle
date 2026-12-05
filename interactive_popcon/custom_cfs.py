"""Cached CFS POPCON reference for the Custom Tokamak, in explorer format.

cfs_comparison/generate_custom_tokamak.py runs CFS once for the reference
machine (physics.CUSTOM_MACHINE) and saves the results. This module reads that
file and returns a grid shaped like the explorer's own results, so the
existing plot and export code can draw it with the same settings.

Plotted quantities use the explorer's definitions:
- auxiliary_W: signed required absorbed power P_loss - P_alpha - P_ohmic
  (CFS natively clips it at zero).
- Q: P_fusion / auxiliary_W where auxiliary_W > 0 (CFS natively divides by
  P_ohmic + launched auxiliary).
- separatrix_W: P_loss - P_rad, unclipped, with CFS's total radiation.
- greenwald_fraction: line-averaged density from the CFS profile / n_G
  (CFS natively uses the volume average).
- beta_N: toroidal beta from <p> = W / (1.5 V) (CFS natively uses total beta).
- h_mode_margin: CFS's own screen, P_sep / P_LH with the isotope-corrected
  Martin threshold and Ryter low-density branch.
"""

from functools import lru_cache
import json
from pathlib import Path

import numpy as np

import physics


RESULTS = Path(__file__).resolve().parent / "cfs_comparison" / "results" / "custom_tokamak"
# Machine inputs that change the CFS result. Screens such as the auxiliary
# ceiling are applied to the saved fields, so they may differ freely.
PHYSICAL_INPUTS = ("major_radius_m", "minor_radius_m", "elongation", "triangularity", "toroidal_field_T",
                   "plasma_current_MA", "H98", "deuterium_fraction", "coulomb_logarithm",
                   "density_exponent", "density_edge_fraction", "temperature_exponent",
                   "temperature_edge_fraction", "helium_fraction", "beryllium_fraction")
MW = 1e6


@lru_cache(maxsize=1)
def load_results():
    """Saved CFS Custom Tokamak results, or (None, None) if not generated yet."""
    results_file = RESULTS / "custom_tokamak_results.json"
    metadata_file = RESULTS / "custom_tokamak_metadata.json"
    if not results_file.exists() or not metadata_file.exists():
        return None, None
    return json.loads(results_file.read_text()), json.loads(metadata_file.read_text())


@lru_cache(maxsize=1)
def reference_fields():
    """CFS results as explorer fields in SI units, [density, temperature]."""
    results, _ = load_results()
    grid, scalars = results["grid"], results["scalars"]
    shape = (len(results["density_20"]), len(results["temperature_keV"]))

    def array(key, factor=1.0):
        # Quantities constant over the grid are saved as one number.
        return np.broadcast_to(np.array(grid[key], dtype=float), shape) * factor

    valid = np.array(grid["valid"], dtype=bool)
    loss = array("loss_MW", MW)
    alpha = array("alpha_MW", MW)
    neutron = array("neutron_MW", MW)
    energy = array("energy_MJ", MW)
    pressure = energy / (1.5 * scalars["volume_m3"])
    machine = physics.CUSTOM_MACHINE
    beta_t = 2 * physics.MU0 * pressure / machine["toroidal_field_T"]**2
    separatrix = array("separatrix_MW", MW)
    margin = array("h_mode_margin")
    fields = {
        "fusion_W": array("fusion_MW", MW), "alpha_W": alpha, "neutron_W": neutron,
        "ohmic_W": array("ohmic_MW", MW), "bremsstrahlung_W": array("brem_MW", MW),
        "loss_W": loss, "scaling_power_W": loss, "transport_W": separatrix, "separatrix_W": separatrix,
        "auxiliary_W": array("aux_MW", MW), "Q": array("Q"), "confinement_time_s": array("tau_s"),
        "thermal_energy_J": energy, "pressure_Pa": pressure, "greenwald_fraction": array("greenwald_line_fraction"),
        "beta_T": beta_t, "beta_N": array("beta_N_harmonized"), "lh_threshold_W": array("lh_MW", MW),
        "h_mode_margin": margin, "wall_loading_W_m2": neutron / scalars["surface_m2"],
        "alpha_heating_fraction": alpha / loss, "line_density_m3": array("line_density_20", 1e20),
        "central_density_m3": array("central_density_20", 1e20),
        "central_temperature_keV": array("central_temperature_keV"),
        "density_weighted_temperature_keV": array("density_weighted_temperature_keV"),
        "loop_voltage_V": array("loop_voltage_V"),
        "resistance_ohm": array("loop_voltage_V") / array("inductive_current_MA", MW),
        "reactivity_m3_s": np.full(shape, np.nan),  # not saved by the CFS run
    }
    fields = {key: np.where(valid, value, np.nan) for key, value in fields.items()}
    with np.errstate(invalid="ignore"):
        fields.update(
            valid=valid, heating_surplus=np.array(grid["heating_surplus"], dtype=bool),
            undefined_Q=np.array(grid["undefined_Q"], dtype=bool),
            negative_transport=~valid & (array("separatrix_MW") < 0),
            h_mode_extrapolation=valid & (margin < 1), alpha_only=valid & (alpha >= loss),
            atomic_extrapolation=np.array(grid["atomic_extrapolation"], dtype=bool),
        )
    return fields


def mismatched_inputs(machine):
    """Applied physical inputs that differ from the machine CFS was run for."""
    _, metadata = load_results()
    reference = metadata["explorer_machine"]
    changed = []
    for key in PHYSICAL_INPUTS:
        if key in machine and not np.isclose(machine[key], reference[key], rtol=1e-3, atol=1e-9):
            changed.append(key)
    return changed


def reference_grid(config):
    """CFS grid for the applied Custom Tokamak screens, plus provenance."""
    results, metadata = load_results()
    if results is None:
        raise FileNotFoundError("Saved CFS results are unavailable. Run cfs_comparison/generate_custom_tokamak.py.")
    fields = {key: value.copy() for key, value in reference_fields().items()}
    # Apply the same screens as the explorer (thresholds from the applied
    # machine) with the shared definitions above.
    constraints, masks, feasible = physics.fire_constraints(config, fields)
    physics.add_feasibility(fields, feasible)
    changed = mismatched_inputs(config["machine"])
    extrapolated = metadata["atomic_data"]["extrapolated_grid_fraction"]
    summary = (f"CFS POPCON {metadata['cfspopcon_version']} · reference Custom Tokamak "
               f"(R 3 m, a 1 m, B 8 T, Iₚ 9 MA, κ 1.70, δ 0.30, H98 1.1)")
    warnings = ["Precomputed CFS POPCON result for the reference Custom Tokamak (R 3 m, a 1 m, B 8 T, Iₚ 9 MA, "
                "κ 1.70, δ 0.30, H98 1.1, pure D–T, grid 0.2–3.0 × 10²⁰ m⁻³ and 2–25 keV). "
                "Editing inputs never reruns CFS; contour and boundary settings only redraw these stored arrays."]
    # Atomic-data extrapolation only matters when impurities are present.
    if any(metadata["input"]["intrinsic_impurity_concentration"].values()):
        warnings.append(f"Radiation uses extrapolated RADAS atomic data at {100 * extrapolated:.0f}% of grid points "
                        "(core above the 10 keV Be or 15 keV He tables).")
    if changed:
        warnings.insert(0, "This CFS result is for the reference Custom Tokamak, not your applied edits to: "
                        + ", ".join(changed) + ". Rerun cfs_comparison/generate_custom_tokamak.py after editing its input.yaml.")
        summary += " · does not match applied inputs"
    return {
        "temperature_keV": np.array(results["temperature_keV"]), "density_20": np.array(results["density_20"]),
        "fields": fields, "constraints": constraints, "constraint_masks": masks,
        "machine": config["machine"], "configuration": config, "grid": physics.CUSTOM_GRID,
        "model": {"id": "cfs", "name": "Custom Tokamak", "mode_label": "CFS POPCON",
                  "summary": summary, "labels": {}},
        "mismatched_inputs": changed, "warnings": warnings,
    }
