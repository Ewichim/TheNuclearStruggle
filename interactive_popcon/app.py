"""Local Flask server. Run with `python app.py` in the ZClass environment.

A calculation request supplies machine and grid or point settings as JSON.
This file reads those settings, calls physics.py, and returns the results as
JSON. The plasma equations and their physical input checks live in physics.py.
"""

# Imports and server settings
import json

import numpy as np
from flask import Flask, Response, render_template, request
from plotly.offline import get_plotlyjs
from werkzeug.exceptions import BadRequest, RequestEntityTooLarge, UnsupportedMediaType

import custom_cfs
import physics
from compare_fire import POINT_ROWS, build_comparison, compare_point, load_benchmark

app = Flask(__name__)
# Requests contain small parameter dictionaries, not full numerical grids.
app.config["MAX_CONTENT_LENGTH"] = 64 * 1024


# Converting Python and NumPy results to JSON
def json_safe(value):
    """Keep invalid physics values as JSON null, including in NumPy arrays."""
    # JSON cannot represent NaN or infinity. Use null for missing results so
    # invalid points and undefined Q are not mistaken for zero-valued data.
    if isinstance(value, dict):
        return {key: json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(item) for item in value]
    if isinstance(value, np.ndarray):
        if value.dtype.kind == "f":
            return np.where(np.isfinite(value), value.astype(object), None).tolist()
        return value.tolist()
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def json_response(value, status=200):
    """Return strict JSON with an HTTP status code (200 means success)."""
    return Response(json.dumps(json_safe(value), allow_nan=False, separators=(",", ":")), status=status, mimetype="application/json")


# Reading submitted settings
def configuration(payload, name, defaults):
    """Allow partial settings, but catch misspelled or unsupported keys."""
    supplied = payload.get(name, {})
    if not isinstance(supplied, dict):
        raise ValueError(f"{name} must be an object.")
    unknown = set(supplied) - set(defaults)
    if unknown:
        raise ValueError(f"Unknown {name} setting: {', '.join(sorted(unknown))}.")
    # Fill omitted settings from the defaults without modifying the originals.
    # Physical ranges are checked when physics.py evaluates the configuration.
    return {**defaults, **supplied}


def request_payload():
    """Read the browser's JSON body and require a dictionary of settings."""
    payload = request.get_json()
    if not isinstance(payload, dict):
        raise ValueError("Send a JSON object containing machine and grid or point settings.")
    return payload


# Page and local plotting library
@app.get("/")
def index():
    """Serve the page; its requests to the API obtain calculated results."""
    return render_template("index.html")


@app.get("/fire-comparison")
def fire_comparison():
    """Show the FIRE defaults and the saved CFS benchmark when available."""
    benchmark, metadata = load_benchmark()
    return render_template("fire_comparison.html", comparison=json_safe(build_comparison()),
                           benchmark=benchmark, metadata=metadata, point_rows=POINT_ROWS,
                           fire_report=physics.FIRE_REPORT)


@app.get("/api/fire-comparison")
def fire_comparison_data():
    """Supply the contour grids and point results for the comparison page."""
    benchmark, metadata = load_benchmark()
    if benchmark:
        benchmark = {**benchmark, "cases": {
            h98: {key: case[key] for key in ("H98", "contours", "point")}
            for h98, case in benchmark["cases"].items()
        }}
    return json_response({**build_comparison(), "benchmark": benchmark,
                          "benchmark_metadata": metadata})


@app.get("/api/fire-comparison/point")
def fire_comparison_point():
    """Evaluate both explorer presets and look up the saved CFS grid point."""
    benchmark, _ = load_benchmark()
    if benchmark is None:
        return json_response({"error": "Saved CFS results are unavailable."}, 404)
    n = request.args.get("density_index", type=int)
    t = request.args.get("temperature_index", type=int)
    if n is None or t is None or not (0 <= n < len(benchmark["density_20"])
                                      and 0 <= t < len(benchmark["temperature_keV"])):
        raise ValueError("Choose a density and temperature from the CFS grid.")
    coordinates = {"density_20": benchmark["density_20"][n], "temperature_keV": benchmark["temperature_keV"][t]}
    points = {mode: compare_point(config, **coordinates)
              for mode, config in build_comparison()["configurations"].items()}
    cfs_points = {}
    for h98, case in benchmark["cases"].items():
        values = {**case["point_grid"], **case["contours"]}
        for key in ("valid", "heating_surplus", "undefined_Q", "atomic_extrapolation"):
            values[key] = case[key]
        cfs_points[h98] = {key: value[n][t] if isinstance(value, list) else value
                           for key, value in values.items()}
    return json_response({"coordinates": coordinates, "points": points, "cfs_points": cfs_points})


@app.get("/vendor/plotly.min.js")
def plotly_bundle():
    """Serve the installed Plotly.js bundle so plotting works offline."""
    # The Python package supplies the local bundle; no CDN or build step.
    response = Response(get_plotlyjs(), mimetype="application/javascript")
    response.cache_control.max_age = 86400
    return response


# Starting configuration for every machine preset
@app.get("/api/defaults")
def defaults():
    """Supply defaults, quantity names and display conversions from physics.py."""
    return json_response({"machine": physics.DEFAULT_MACHINE, "grid": physics.DEFAULT_GRID,
                          "point": physics.DEFAULT_POINT, "quantities": physics.QUANTITIES,
                          "model": {"id": "uniform-dt", "constants": physics.MODEL_CONSTANTS},
                          "presets": {
                              "iter": {"name": "ITER-like reference"},
                              "fire": {"name": "FIRE", "full_name": "FIRE — Fusion Ignition Research Experiment",
                                       "machine": physics.FIRE_MACHINE, "grid": physics.FIRE_GRID,
                                       "point": physics.FIRE_POINT, "quantities": physics.FIRE_QUANTITIES,
                                       "model_options": physics.MODEL_OPTIONS, "model_inputs": physics.MODEL_INPUTS,
                                       "models": {"basic": physics.BASIC_MODELS, "advanced": physics.ADVANCED_MODELS},
                                       "enforcement": physics.CONSTRAINT_DEFAULTS,
                                       "constraint_labels": {key: row[0] for key, row in physics.CONSTRAINTS.items()},
                                       "categories": physics.CONSTRAINT_CATEGORIES, "targets": physics.FIRE_TARGETS,
                                       "history": physics.FIRE_HISTORY, "history_source": physics.FIRE_REPORT},
                              "custom": {"name": "Custom Tokamak", "full_name": "Custom Tokamak (fictional benchmark)",
                                         "machine": physics.CUSTOM_MACHINE, "grid": physics.CUSTOM_GRID,
                                         "point": physics.CUSTOM_POINT, "quantities": physics.CUSTOM_QUANTITIES,
                                         "model_options": physics.MODEL_OPTIONS, "model_inputs": physics.MODEL_INPUTS,
                                         "models": {"basic": physics.CUSTOM_BASIC_MODELS, "advanced": physics.CUSTOM_ADVANCED_MODELS},
                                         "enforcement": physics.CUSTOM_ENFORCEMENT,
                                         "constraint_labels": {key: physics.CUSTOM_CONSTRAINT_TEXT.get(key, row)[0]
                                                               for key, row in physics.CONSTRAINTS.items()},
                                         "categories": physics.CONSTRAINT_CATEGORIES, "targets": {},
                                         "plot_defaults": physics.CUSTOM_PLOT_DEFAULTS,
                                         "cfs_available": custom_cfs.load_results()[0] is not None},
                          },
                          "metadata": {"density_unit": "10²⁰ m⁻³", "field_units": "SI; conversions in quantities",
                                       "grid_order": ["density", "temperature"], "grid_max_points_per_axis": 501,
                                       "scenario": "ITER-like educational reference"}})


def applied_configuration(payload):
    """Resolve machine defaults and filter inactive FIRE options on the server."""
    machine_id = payload.get("machine_id", "iter")
    if machine_id == "iter":
        if payload.get("mode", "reference") != "reference":
            raise ValueError("The ITER-like preset uses reference physics.")
        machine = configuration(payload, "machine", physics.DEFAULT_MACHINE)
        return {"machine_id": "iter", "mode": "reference", "machine": machine}
    if machine_id not in physics.FIRE_MODE_MACHINES:
        raise ValueError("Unknown machine preset.")
    custom = machine_id == "custom"
    mode = payload.get("mode", "basic")
    machine = configuration(payload, "machine", physics.CUSTOM_MACHINE if custom else physics.FIRE_MACHINE)
    models = configuration(payload, "models", physics.CUSTOM_ADVANCED_MODELS if custom else physics.ADVANCED_MODELS)
    enforcement = configuration(payload, "enforcement", physics.CUSTOM_ENFORCEMENT if custom else physics.CONSTRAINT_DEFAULTS)
    return physics.validate_fire_config(mode, machine, models, enforcement, machine_id)


def model_metadata(config):
    if config["machine_id"] == "iter":
        return {"id": "uniform-dt", "name": "ITER-like reference",
                "constants": physics.MODEL_CONSTANTS, "summary": "Uniform pure D–T · IPB98(y,2)"}
    models = config["models"]
    name = "Custom Tokamak" if config["machine_id"] == "custom" else "FIRE"
    return {"id": config["machine_id"] + "-" + config["mode"], "name": name,
            "mode_label": config["mode"].capitalize() + " physics",
            "constants": physics.FIRE_CONSTANTS,
            "labels": {key: physics.MODEL_OPTIONS[key][value] for key, value in models.items()},
            "summary": " · ".join([
                physics.MODEL_OPTIONS["geometry"][models["geometry"]],
                f'{models["density"]} nₑ / {models["temperature"]} T',
                physics.MODEL_OPTIONS["composition"][models["composition"]],
                physics.MODEL_OPTIONS["confinement"][models["confinement"]],
                "transport loss" if models["loss"] == "corrected" else "total loss",
            ])}


def preset_defaults(config):
    """Default grid and inspected point for the applied machine preset."""
    if config["machine_id"] == "fire":
        return physics.FIRE_GRID, physics.FIRE_POINT
    if config["machine_id"] == "custom":
        return physics.CUSTOM_GRID, physics.CUSTOM_POINT
    return physics.DEFAULT_GRID, physics.DEFAULT_POINT


# Calculation endpoints
# Input density uses 10^20 m^-3; physics.py converts it to SI. Returned fields
# use SI units, with grid rows representing density and columns temperature.
@app.post("/api/calculate")
def calculate():
    """Evaluate a density–temperature grid and return fields, masks and checks."""
    payload = request_payload()
    config = applied_configuration(payload)
    machine = config["machine"]
    grid = configuration(payload, "grid", preset_defaults(config)[0])
    result = physics.calculate_grid(machine, grid, config)
    if "warnings" not in result:
        result["warnings"] = physics.model_warnings(result["fields"])
    result.update(machine=machine, grid=grid, configuration=config, model=model_metadata(config))
    return json_response(result)


@app.post("/api/point")
def point():
    """Evaluate one exact operating point, including intermediate quantities."""
    payload = request_payload()
    config = applied_configuration(payload)
    machine = config["machine"]
    selected = configuration(payload, "point", preset_defaults(config)[1])
    result = physics.calculate_point(machine, selected["density_20"], selected["temperature_keV"], config)
    result.update(machine=machine, point=selected, configuration=config, model=model_metadata(config))
    return json_response(result)


@app.post("/api/cfs-reference")
def cfs_reference():
    """Saved CFS POPCON grid for the Custom Tokamak, with the applied screens.

    CFS is not run here. The result always describes the reference machine;
    the response lists applied physical inputs that differ from it.
    """
    config = applied_configuration(request_payload())
    if config["machine_id"] != "custom":
        raise ValueError("The CFS reference is available for the Custom Tokamak only.")
    try:
        return json_response(custom_cfs.reference_grid(config))
    except FileNotFoundError as error:
        return json_response({"error": str(error)}, 404)


# Input errors
# HTTP 400 tells the caller to correct its settings. Return the explanation in
# the same JSON format used by successful responses so it can be displayed.
@app.errorhandler(ValueError)
@app.errorhandler(OverflowError)
@app.errorhandler(BadRequest)
@app.errorhandler(UnsupportedMediaType)
@app.errorhandler(RequestEntityTooLarge)
def invalid_input(error):
    """Return a readable message for invalid parameters or malformed requests."""
    return json_response({"error": str(error)}, 400)


# Start the local server
# 127.0.0.1 makes the app available only on this computer, at port 5000.
if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5000, debug=False)
