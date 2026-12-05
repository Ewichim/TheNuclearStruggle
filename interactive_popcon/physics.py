"""Steady D–T POPCON for the ITER-like reference and FIRE presets.

The calculation follows geometry, plasma state, fusion, heating and losses,
then steady power balance and operating limits. The equations work with either
one operating point or NumPy arrays covering a density–temperature grid.

Powers use W, stored energy uses J, density uses m^-3 and temperature uses keV.
The grid and point entry functions accept density in units of 10^20 m^-3 and
convert it to SI before evaluating the equations. This module can be used
directly from Python; app.py handles communication with the webpage.
"""

# Imports and physical constants
import math
from functools import lru_cache

import numpy as np

# Convert particle energies to joules before calculating pressure or power.
KEV_TO_J = 1.602176634e-16
MEV_TO_J = 1.602176634e-13
MU0 = 4 * np.pi * 1e-7  # Vacuum permeability [H/m], used in plasma beta.
Z_EFF = 1.0  # Fully ionized pure D–T; there are no impurities in this model.

# Model inputs with fixed values. The API exposes these same objects for the
# read-only coefficient tables and for substitution in the educational traces.
MEGA = 1e6
DENSITY_19 = 1e19
DENSITY_20 = 1e20
CM3_TO_M3 = 1e-6
ALPHA_MEV = 3.5
NEUTRON_MEV = 14.1
DEUTERIUM_MASS_AMU = 2
TRITIUM_MASS_AMU = 3

BOSCH_HALE = {
    "c1": 1.17302e-9, "c2": 1.51361e-2, "c3": 7.51886e-2,
    "c4": 4.60643e-3, "c5": 1.35000e-2, "c6": -1.06750e-4, "c7": 1.36600e-5,
    "gamow": 34.3827, "reduced_mass_keV": 1124656,
}
IPB98 = {
    "coefficient": 0.0562, "current": 0.93, "field": 0.15, "density": 0.41,
    "radius": 1.97, "inverse_aspect_ratio": 0.58, "elongation": 0.78, "mass": 0.19,
    "power": -0.69, "stored_energy_exponent": 0.31,
}
BREMSSTRAHLUNG_COEFFICIENT = 5.35e-37
SPITZER_COEFFICIENT = 1.65e-9
SPITZER_TEMPERATURE_EXPONENT = 1.5
MARTIN = {"coefficient": 0.0488, "density": 0.717, "field": 0.803, "surface": 0.941}

MODEL_CONSTANTS = {
    "units": {"keV_to_J": KEV_TO_J, "MeV_to_J": MEV_TO_J, "mu0": MU0, "mega": MEGA,
              "density_19": DENSITY_19, "density_20": DENSITY_20, "cm3_to_m3": CM3_TO_M3},
    "reaction": {"alpha_MeV": ALPHA_MEV, "neutron_MeV": NEUTRON_MEV,
                 "total_MeV": ALPHA_MEV + NEUTRON_MEV, "deuterium_amu": DEUTERIUM_MASS_AMU,
                 "tritium_amu": TRITIUM_MASS_AMU},
    "bosch_hale": BOSCH_HALE,
    "ipb98": IPB98,
    "radiation": {"coefficient": BREMSSTRAHLUNG_COEFFICIENT, "zeff": Z_EFF},
    "spitzer": {"coefficient": SPITZER_COEFFICIENT, "temperature_exponent": SPITZER_TEMPERATURE_EXPONENT},
    "martin": MARTIN,
}

# Default inputs: ITER-like educational reference
# These settings define the starting scenario. The auxiliary, fusion, density
# and beta thresholds are illustrative boundaries, not official ITER limits.
DEFAULT_MACHINE = {
    "major_radius_m": 6.2, "minor_radius_m": 2.0, "elongation": 1.7,
    "toroidal_field_T": 5.3, "plasma_current_MA": 15.0, "H98": 1.0,
    "deuterium_fraction": 0.5, "coulomb_logarithm": 17.0,
    "ohmic_heating": True, "auxiliary_ceiling_MW": 120.0,
    "fusion_boundary_MW": 500.0, "greenwald_fraction_limit": 1.0,
    "beta_N_limit": 2.5,
}
DEFAULT_GRID = {
    "temperature_min_keV": 3.0, "temperature_max_keV": 25.0,
    "temperature_points": 241, "density_min_20": 0.2,
    "density_max_20": 1.5, "density_points": 221,
}
DEFAULT_POINT = {"temperature_keV": 10.0, "density_20": 1.0}

# Display settings for calculated quantities
# Display value = SI result * factor. Levels use the displayed units.
# The webpage reads this dictionary to populate its contour picker; changing
# colors or contour levels here does not change any physical equation below.
QUANTITIES = {
    "fusion_W": {"name": "Fusion power", "unit": "MW", "factor": 1e-6, "levels": [100, 250, 500, 1000, 2000], "color": "#b54739", "style": "solid"},
    "auxiliary_W": {"name": "Required auxiliary heating", "unit": "MW", "factor": 1e-6, "levels": [10, 30, 60, 120], "color": "#2368a0", "style": "dash"},
    "Q": {"name": "Fusion gain Q", "unit": "", "factor": 1, "levels": [1, 5, 10, 20, 50], "color": "#7952a5", "style": "dot"},
    "alpha_W": {"name": "Alpha heating", "unit": "MW", "factor": 1e-6, "levels": [20, 50, 100, 200], "color": "#be7627", "style": "solid"},
    "neutron_W": {"name": "Neutron power", "unit": "MW", "factor": 1e-6, "levels": [100, 500, 1000], "color": "#777156", "style": "solid"},
    "ohmic_W": {"name": "Ohmic heating", "unit": "MW", "factor": 1e-6, "levels": [0.1, 0.3, 1, 2], "color": "#678746", "style": "solid"},
    "bremsstrahlung_W": {"name": "Bremsstrahlung", "unit": "MW", "factor": 1e-6, "levels": [5, 10, 20, 40], "color": "#a75c83", "style": "solid"},
    "loss_W": {"name": "Total thermal loss", "unit": "MW", "factor": 1e-6, "levels": [50, 100, 250, 500], "color": "#536c7e", "style": "solid"},
    "transport_W": {"name": "Transport power", "unit": "MW", "factor": 1e-6, "levels": [20, 50, 100, 250], "color": "#397f78", "style": "solid"},
    "separatrix_W": {"name": "Separatrix power", "unit": "MW", "factor": 1e-6, "levels": [20, 50, 100, 250], "color": "#267b8f", "style": "solid"},
    "confinement_time_s": {"name": "Confinement time", "unit": "s", "factor": 1, "levels": [0.5, 1, 2, 3, 5], "color": "#537ca2", "style": "solid"},
    "thermal_energy_J": {"name": "Stored thermal energy", "unit": "MJ", "factor": 1e-6, "levels": [100, 250, 500, 1000], "color": "#99713d", "style": "solid"},
    "pressure_Pa": {"name": "Plasma pressure", "unit": "kPa", "factor": 1e-3, "levels": [100, 250, 500, 1000], "color": "#ab5871", "style": "solid"},
    "greenwald_fraction": {"name": "Greenwald fraction", "unit": "", "factor": 1, "levels": [0.5, 0.75, 1], "color": "#2b8055", "style": "dashdot"},
    "beta_T": {"name": "Toroidal beta", "unit": "%", "factor": 100, "levels": [1, 2, 3, 4], "color": "#af5787", "style": "solid"},
    "beta_N": {"name": "Normalized beta", "unit": "βN", "factor": 1, "levels": [1, 2, 2.5, 3], "color": "#a43979", "style": "dashdot"},
    "lh_threshold_W": {"name": "Martin L–H threshold", "unit": "MW", "factor": 1e-6, "levels": [30, 50, 75, 100], "color": "#9b781d", "style": "dot"},
    "reactivity_m3_s": {"name": "D–T reactivity", "unit": "m³/s", "factor": 1, "levels": [1e-23, 1e-22, 3e-22, 5e-22], "color": "#667db4", "style": "solid"},
}

# Input validation
# Reject invalid settings before evaluating equations. Mathematical validity
# of a calculated plasma state is checked separately in calculate_popcon().
def finite_number(value, name):
    """Reject booleans, strings, and nonfinite numerical inputs."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name} must be a finite number.")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite.")
    return value


def validate_machine(machine):
    """Validate the original machine parameters without changing their meaning."""
    for key in DEFAULT_MACHINE:
        if key == "ohmic_heating":
            if not isinstance(machine.get(key), (bool, np.bool_)):
                raise ValueError("ohmic_heating must be true or false.")
            continue
        value = finite_number(machine.get(key), key)
        if key == "deuterium_fraction":
            if not 0 <= value <= 1:
                raise ValueError("deuterium_fraction must lie between 0 and 1.")
        elif value <= 0:
            raise ValueError(f"{key} must be positive.")
    if machine["major_radius_m"] <= machine["minor_radius_m"]:
        raise ValueError("major_radius_m must exceed minor_radius_m.")


def validate_grid(grid):
    """Bound the web grid size; temperature stays in the Bosch–Hale fit range."""
    for key in DEFAULT_GRID:
        value = finite_number(grid.get(key), key)
        if key.endswith("points") and (not isinstance(value, (int, np.integer)) or not 2 <= value <= 501):
            raise ValueError(f"{key} must be an integer between 2 and 501.")
    if not 0.2 <= grid["temperature_min_keV"] < grid["temperature_max_keV"] <= 100:
        raise ValueError("Temperature bounds must increase within 0.2–100 keV.")
    if not 0 < grid["density_min_20"] < grid["density_max_20"]:
        raise ValueError("Density bounds must be positive and increasing.")
    if not np.isfinite(grid["density_max_20"] * DENSITY_20):
        raise ValueError("Density bounds exceed the SI numerical range.")

# Elliptical torus geometry
def elliptical_geometry(machine):
    """Uniform elliptical torus: areas [m²], perimeter [m], volume [m³]."""
    major_radius_m = machine["major_radius_m"]
    minor_radius_m = machine["minor_radius_m"]
    vertical_radius_m = machine["elongation"] * minor_radius_m
    # Integrate one quadrant of the ellipse boundary, then multiply by four.
    # This gives the perimeter used in the toroidal plasma surface area.
    angle = np.linspace(0, np.pi / 2, 4097)
    arc_length_m = np.sqrt(minor_radius_m**2 * np.sin(angle)**2 + vertical_radius_m**2 * np.cos(angle)**2)
    perimeter_m = 4 * np.trapezoid(arc_length_m, angle)
    area_m2 = np.pi * machine["elongation"] * minor_radius_m**2
    # Revolving the symmetric cross section through a distance 2πR gives
    # V = 2πR A and S = 2πR L, where L is the ellipse perimeter.
    geometry = {
        "cross_section_m2": area_m2, "ellipse_perimeter_m": perimeter_m,
        "volume_m3": 2 * np.pi * major_radius_m * area_m2,
        "surface_m2": 2 * np.pi * major_radius_m * perimeter_m,
        "aspect_ratio": major_radius_m / minor_radius_m,
        "inverse_aspect_ratio": minor_radius_m / major_radius_m,
    }
    for name, value in geometry.items():
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"Machine settings give an invalid {name}.")
    return geometry

# Plasma state and stored thermal energy
def plasma_state(density_m3, temperature_keV, volume_m3):
    """Pure fully ionized D–T, ni=ne and Ti=Te: pressure [Pa], thermal energy [J]."""
    temperature_J = temperature_keV * KEV_TO_J
    # Electrons and ions each contribute n_e*T to pressure because n_i = n_e
    # and T_i = T_e. Their combined thermal energy is (3/2)*p*V = 3*n_e*T*V.
    pressure_Pa = 2 * density_m3 * temperature_J
    return pressure_Pa, 1.5 * pressure_Pa * volume_m3


# D–T reactivity and fusion power
def dt_reactivity(temperature_keV):
    """Bosch–Hale (1992), Table VII: reactivity [m³/s], T in 0.2–100 keV."""
    temperature = np.asarray(temperature_keV, dtype=float)
    # Outside the fit's stated range, return a missing value rather than
    # extrapolating the reaction rate to unsupported temperatures.
    temperature = np.where(np.isfinite(temperature) & (temperature >= 0.2) & (temperature <= 100), temperature, np.nan)
    # Bosch–Hale Table VII coefficients for D–T. Theta and xi are the fit's
    # effective-temperature and tunnelling parameters; T is in keV here.
    c1, c2, c3, c4, c5, c6, c7 = (BOSCH_HALE[f"c{i}"] for i in range(1, 8))
    theta = temperature / (1 - temperature * (c2 + temperature * (c4 + temperature * c6)) / (1 + temperature * (c3 + temperature * (c5 + temperature * c7))))
    xi = (BOSCH_HALE["gamow"]**2 / (4 * theta))**(1 / 3)
    # The fit returns cm³/s. Convert to m³/s.
    return CM3_TO_M3 * c1 * theta * np.sqrt(xi / (BOSCH_HALE["reduced_mass_keV"] * temperature**3)) * np.exp(-3 * xi)


def fusion_power(density_m3, reactivity_m3_s, deuterium_fraction, volume_m3):
    """Uniform D–T reaction rate: alpha [W], neutron [W]; energies 3.5/14.1 MeV."""
    deuterium_m3 = deuterium_fraction * density_m3
    tritium_m3 = (1 - deuterium_fraction) * density_m3
    # D and T are distinct reactants, so n_D*n_T counts reaction pairs without
    # the factor of 1/2 used for identical species. The rate is reactions/s.
    reaction_rate_s = volume_m3 * deuterium_m3 * tritium_m3 * reactivity_m3_s
    # Keep alpha and neutron powers separate: only alphas heat the plasma.
    return reaction_rate_s * ALPHA_MEV * MEV_TO_J, reaction_rate_s * NEUTRON_MEV * MEV_TO_J

# Ohmic heating
def ohmic_power(temperature_keV, machine, geometry):
    """Classical parallel Spitzer η and uniform j: Ohmic power [W], T [keV]."""
    if not machine["ohmic_heating"]:
        return np.zeros_like(temperature_keV, dtype=float)
    # The classical resistivity decreases as T^(-3/2). Current density is
    # assumed uniform over the elliptical cross section, with I converted to A.
    resistivity_ohm_m = SPITZER_COEFFICIENT * machine["coulomb_logarithm"] / temperature_keV**SPITZER_TEMPERATURE_EXPONENT
    current_density_A_m2 = machine["plasma_current_MA"] * MEGA / geometry["cross_section_m2"]
    return resistivity_ohm_m * current_density_A_m2**2 * geometry["volume_m3"]


# Bremsstrahlung radiation
def bremsstrahlung_power(density_m3, temperature_keV, volume_m3):
    """Optically thin electron–ion radiation [W]; n [m^-3], T [keV], Zeff=1."""
    # This coefficient requires density in m^-3 and temperature in keV.
    # MIT PSFC Magnetic Fusion Energy Formulary (2014), §10.1.
    return BREMSSTRAHLUNG_COEFFICIENT * Z_EFF * density_m3**2 * np.sqrt(temperature_keV) * volume_m3


# IPB98(y,2) confinement and total thermal loss
def confinement_factor(density_m3, machine, geometry):
    """IPB98(y,2) K [s] with numerical loss power in MW; Doyle (2007), Eq. 30."""
    mean_ion_mass_amu = DEUTERIUM_MASS_AMU * machine["deuterium_fraction"] + TRITIUM_MASS_AMU * (1 - machine["deuterium_fraction"])
    # K collects every scaling factor except loss power. The empirical fit
    # uses current in MA, field in T, density in 10^19 m^-3 and radius in m.
    return (IPB98["coefficient"] * machine["H98"] * machine["plasma_current_MA"]**IPB98["current"]
            * machine["toroidal_field_T"]**IPB98["field"] * (density_m3 / DENSITY_19)**IPB98["density"]
            * machine["major_radius_m"]**IPB98["radius"] * geometry["inverse_aspect_ratio"]**IPB98["inverse_aspect_ratio"]
            * machine["elongation"]**IPB98["elongation"] * mean_ion_mass_amu**IPB98["mass"])


def ipb98_loss_power(density_m3, thermal_energy_J, machine, geometry):
    """Solve W=τE*Ploss with τE=K*(Ploss/MW)^-0.69; return W and seconds.

    Ploss includes radiation, following the original total thermal loss convention.
    """
    factor_s = confinement_factor(density_m3, machine, geometry)
    # W = K*(P_loss/MW)^(-0.69)*P_loss leaves a power exponent of 0.31.
    # Divide stored energy by 1e6*K to solve for numerical MW, then convert to W.
    loss_W = MEGA * (thermal_energy_J / (MEGA * factor_s))**(1 / IPB98["stored_energy_exponent"])
    return loss_W, thermal_energy_J / loss_W


# Steady state power balance and fusion gain
def power_balance(loss_W, bremsstrahlung_W, alpha_W, ohmic_W):
    """Required external heating and transport [W]; subtract radiation once."""
    # P_aux + P_alpha + P_OH = P_loss; neutrons contribute no plasma heating.
    # Confinement already gives total loss, including radiation. Subtracting
    # bremsstrahlung isolates transport rather than adding another loss term.
    return loss_W - alpha_W - ohmic_W, loss_W - bremsstrahlung_W


def fusion_gain(fusion_W, auxiliary_W, valid):
    """This model's Q=Pfus/Paux for positive required auxiliary heating only."""
    gain = np.full(np.shape(fusion_W), np.nan)
    # Leave Q undefined at invalid points and when required auxiliary <= 0.
    np.divide(fusion_W, auxiliary_W, out=gain, where=valid & (auxiliary_W > 0))
    return np.where(np.isfinite(gain), gain, np.nan)

# Operational boundaries
# These quantities describe empirical screens and scenario limits. Crossing a
# boundary is different from a calculation becoming physically inconsistent.
def operating_limits(density_m3, pressure_Pa, machine, geometry):
    """Greenwald n [m^-3], βT, βN, Martin deuterium L–H screen [W].

    Sources: Greenwald (1988), Troyon (1984), Martin and Takizuka (2008).
    The original model applies the Martin screen to TOTAL loss, not separatrix power.
    """
    greenwald_m3 = DENSITY_20 * machine["plasma_current_MA"] / (np.pi * machine["minor_radius_m"]**2)
    # beta_T compares thermal pressure with magnetic pressure. beta_N uses
    # beta_T in percent, a in m, B in T and plasma current in MA.
    beta_T = 2 * MU0 * pressure_Pa / machine["toroidal_field_T"]**2
    beta_N = 100 * beta_T * machine["minor_radius_m"] * machine["toroidal_field_T"] / machine["plasma_current_MA"]
    # Martin's deuterium threshold is retained as an approximate D–T screen.
    lh_W = MEGA * MARTIN["coefficient"] * (density_m3 / DENSITY_20)**MARTIN["density"] * machine["toroidal_field_T"]**MARTIN["field"] * geometry["surface_m2"]**MARTIN["surface"]
    return greenwald_m3, beta_T, beta_N, lh_W

# Complete plasma calculation: shared by grid and single-point evaluations
def calculate_popcon(density_m3, temperature_keV, machine, geometry):
    """Evaluate SI fields with the original masks; array shape is preserved.

    Limits are separate from validity. Invalid transport/nonfinite points become
    NaN; signed auxiliary heating remains available on valid points.
    """
    # Broadcasting lets the same equations handle a scalar point or a whole
    # grid. Unsupported coordinates become NaN before entering the equations.
    density_m3, temperature_keV = np.broadcast_arrays(np.asarray(density_m3, dtype=float), np.asarray(temperature_keV, dtype=float))
    input_valid = (np.isfinite(density_m3) & (density_m3 > 0) & np.isfinite(temperature_keV)
                   & (temperature_keV >= 0.2) & (temperature_keV <= 100))
    density = np.where(input_valid, density_m3, np.nan)
    temperature = np.where(input_valid, temperature_keV, np.nan)
    # Mask nonfinite results below. Suppress numerical warnings here because
    # invalid coordinates can otherwise generate many identical warnings.
    with np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore"):
        # First determine the plasma state and nuclear reaction rate, then
        # evaluate heating, radiation and the confinement-implied total loss.
        pressure_Pa, thermal_energy_J = plasma_state(density, temperature, geometry["volume_m3"])
        reactivity_m3_s = dt_reactivity(temperature)
        alpha_W, neutron_W = fusion_power(density, reactivity_m3_s, machine["deuterium_fraction"], geometry["volume_m3"])
        ohmic_W = ohmic_power(temperature, machine, geometry)
        brem_W = bremsstrahlung_power(density, temperature, geometry["volume_m3"])
        loss_W, confinement_time_s = ipb98_loss_power(density, thermal_energy_J, machine, geometry)
        auxiliary_W, transport_W = power_balance(loss_W, brem_W, alpha_W, ohmic_W)
        fusion_W = alpha_W + neutron_W
        greenwald_m3, beta_T, beta_N, lh_W = operating_limits(density, pressure_Pa, machine, geometry)
        # Return quantities in SI. In this simplified model transport power
        # is also the separatrix power; output names make that choice explicit.
        results = {
            "pressure_Pa": pressure_Pa, "thermal_energy_J": thermal_energy_J,
            "reactivity_m3_s": reactivity_m3_s, "alpha_W": alpha_W,
            "neutron_W": neutron_W, "fusion_W": fusion_W, "ohmic_W": ohmic_W,
            "bremsstrahlung_W": brem_W, "loss_W": loss_W, "transport_W": transport_W,
            "separatrix_W": transport_W, "auxiliary_W": auxiliary_W,
            "confinement_time_s": confinement_time_s,
            "greenwald_fraction": density / greenwald_m3,
            "beta_T": beta_T, "beta_N": beta_N, "lh_threshold_W": lh_W,
        }
        # Negative transport cannot satisfy this loss split. In contrast,
        # negative auxiliary power is kept so a heating surplus can be shown.
        valid = input_valid.copy()
        for value in results.values():
            valid &= np.isfinite(value)
        valid &= (transport_W >= 0) & (loss_W > 0) & (confinement_time_s > 0)
        for name, value in results.items():
            results[name] = np.where(valid, value, np.nan)
        results["Q"] = fusion_gain(fusion_W, auxiliary_W, valid)
    # These masks describe different situations. H-mode extrapolation follows
    # the original total-loss screen, not a comparison using separatrix power.
    results["valid"] = valid
    results["heating_surplus"] = valid & (auxiliary_W < 0)
    results["h_mode_extrapolation"] = valid & (loss_W < lh_W)
    return results


def add_feasibility(fields, configured):
    """Keep constraint satisfaction and supplied steady state distinct."""
    fields["feasible"] = configured
    fields["steady_state_feasible"] = configured & (fields["auxiliary_W"] >= 0)


def reference_constraints(machine, fields):
    """Apply the original reference screens at a point or over the grid."""
    valid = fields["valid"]
    limits = {
        "greenwald": valid & (fields["greenwald_fraction"] <= machine["greenwald_fraction_limit"]),
        "beta": valid & (fields["beta_N"] <= machine["beta_N_limit"]),
        "auxiliary": valid & (fields["auxiliary_W"] <= machine["auxiliary_ceiling_MW"] * MEGA),
        "fusion": valid & (fields["fusion_W"] <= machine["fusion_boundary_MW"] * MEGA),
        "h_mode": valid & ~fields["h_mode_extrapolation"],
    }
    add_feasibility(fields, np.logical_and.reduce(list(limits.values())))
    return limits


# Density–temperature grid
def calculate_grid(machine, grid, config=None):
    """Calculate geometry once; return fields [density index, temperature index]."""
    validate_grid(grid)
    if config and config["machine_id"] in FIRE_MODE_MACHINES:
        return fire_solution(config, grid=grid)
    validate_machine(machine)
    geometry = elliptical_geometry(machine)
    temperature_keV = np.linspace(grid["temperature_min_keV"], grid["temperature_max_keV"], grid["temperature_points"])
    density_20 = np.linspace(grid["density_min_20"], grid["density_max_20"], grid["density_points"])
    # Convert density to SI at this boundary. meshgrid makes rows density and
    # columns temperature, matching the plot's vertical and horizontal axes.
    temperature_mesh, density_mesh = np.meshgrid(temperature_keV, density_20 * DENSITY_20)
    fields = calculate_popcon(density_mesh, temperature_mesh, machine, geometry)
    reference_constraints(machine, fields)
    return {"temperature_keV": temperature_keV, "density_20": density_20,
            "geometry": geometry, "fields": fields, "consistency": check_power_balance(fields)}


# One operating point and its intermediate quantities
def calculate_point(machine, density_20, temperature_keV, config=None):
    """Evaluate one exact coordinate; web density is in 10^20 m^-3 units."""
    finite_number(density_20, "density_20")
    finite_number(temperature_keV, "temperature_keV")
    if density_20 <= 0 or not np.isfinite(density_20 * DENSITY_20):
        raise ValueError("density_20 must be positive and within the SI numerical range.")
    if not 0.2 <= temperature_keV <= 100:
        raise ValueError("temperature_keV must be within 0.2–100 keV.")
    if config and config["machine_id"] in FIRE_MODE_MACHINES:
        return fire_solution(config, point={"density_20": density_20, "temperature_keV": temperature_keV})
    validate_machine(machine)
    geometry = elliptical_geometry(machine)
    density_m3 = density_20 * DENSITY_20
    # Evaluate the same equations as the grid, at the exact requested point.
    # Results are calculated directly rather than interpolated from contours.
    fields = calculate_popcon(density_m3, temperature_keV, machine, geometry)
    # Expose the inputs and intermediate values for inspecting each equation.
    # Density outputs with the suffix _20 stay in units of 10^20 m^-3.
    greenwald_m3 = DENSITY_20 * machine["plasma_current_MA"] / (np.pi * machine["minor_radius_m"]**2)
    intermediate = {
        "density_20": density_20, "temperature_keV": temperature_keV,
        "ion_density_20": density_20,
        "deuterium_density_20": machine["deuterium_fraction"] * density_20,
        "tritium_density_20": (1 - machine["deuterium_fraction"]) * density_20,
        "temperature_J": temperature_keV * KEV_TO_J,
        "reaction_rate_s": fields["alpha_W"] / (ALPHA_MEV * MEV_TO_J),
        "confinement_factor_s": confinement_factor(density_m3, machine, geometry),
        "resistivity_ohm_m": SPITZER_COEFFICIENT * machine["coulomb_logarithm"] / temperature_keV**SPITZER_TEMPERATURE_EXPONENT,
        "current_density_A_m2": machine["plasma_current_MA"] * MEGA / geometry["cross_section_m2"],
        "greenwald_density_20": greenwald_m3 / DENSITY_20,
    }
    limits = reference_constraints(machine, fields)
    return {"fields": fields, "geometry": geometry, "intermediate": intermediate,
            "limits": limits, "consistency": check_power_balance(fields), "warnings": model_warnings(fields)}

# Numerical consistency checks and model warnings
def check_power_balance(results):
    """Check heating, total loss split and fusion partition on valid points."""
    valid = results["valid"]
    count = int(np.count_nonzero(valid))
    if not count:
        return {"valid_points": 0, "maximum_relative_balance_error": None}
    # Compare both forms of total loss and check the fusion-energy partition.
    # Restrict checks to valid points; a surplus still obeys the signed balance.
    heating_W = results["auxiliary_W"] + results["alpha_W"] + results["ohmic_W"]
    losses_W = results["transport_W"] + results["bremsstrahlung_W"]
    np.testing.assert_allclose(heating_W[valid], results["loss_W"][valid], rtol=5e-14)
    np.testing.assert_allclose(losses_W[valid], results["loss_W"][valid], rtol=5e-14)
    np.testing.assert_allclose(results["fusion_W"][valid], (results["alpha_W"] + results["neutron_W"])[valid], rtol=5e-14)
    residual = np.abs(heating_W[valid] - losses_W[valid]) / results["loss_W"][valid]
    return {"valid_points": count, "maximum_relative_balance_error": float(np.max(residual))}


def model_warnings(fields):
    """Describe masks without treating an operational boundary as invalidity."""
    warnings = []
    if np.any(~fields["valid"]):
        warnings.append("Invalid points have negative transport power or nonfinite results; their fields are missing.")
    if np.any(fields["heating_surplus"]):
        warnings.append("Heating surplus: required auxiliary power is negative. Q is undefined; a negative heating system is not implied.")
    if np.any(fields["h_mode_extrapolation"]):
        warnings.append("H-mode extrapolation: total thermal loss is below the Martin deuterium L–H threshold.")
    return warnings


# FIRE design inputs and model choices
# PPPL-3646 Table 1 and §2 supply the machine design and reference pulse.
# Profile shapes, mixture, H20 and Coulomb logarithm are editable assumptions.
# alpha_n = 0.2 and alpha_T = 1.35 are the Table 1 "0D analysis" exponents.
# With our 0.1 edge offset, alpha_T = 1.35 gives T(0)/<T> = 2.05 (Table 1: 2.0).
FIRE_MACHINE = {
    **DEFAULT_MACHINE, "major_radius_m": 2.14, "minor_radius_m": 0.595,
    "elongation": 2.0, "triangularity": 0.7, "toroidal_field_T": 10.0,
    "plasma_current_MA": 7.7, "H98": 1.07, "H20": 1.0,
    "density_exponent": 0.2, "density_edge_fraction": 0.3,
    "temperature_exponent": 1.35, "temperature_edge_fraction": 0.1,
    "helium_fraction": 0.02, "beryllium_fraction": 0.03,
    "auxiliary_ceiling_MW": 20.0, "fusion_boundary_MW": 200.0,
    "h_mode_margin_limit": 1.0, "wall_area_m2": 0.0, "wall_loading_limit": 0.0,
}
del FIRE_MACHINE["ohmic_heating"]
FIRE_GRID = {**DEFAULT_GRID, "temperature_min_keV": 2.0, "temperature_max_keV": 20.0,
             "temperature_points": 181, "density_min_20": 0.5, "density_max_20": 8.0,
             "density_points": 151}
FIRE_POINT = {"temperature_keV": 6.0, "density_20": 4.4}

# First option in each set is the fixed Basic formulation.
MODEL_OPTIONS = {
    "geometry": {"elliptical": "Elliptical", "shaped": "Triangular shaped",
                 "equivalent": "Equivalent-area ellipse"},
    "density": {"uniform": "Uniform", "radial": "Radial"},
    "temperature": {"uniform": "Uniform", "radial": "Radial"},
    "composition": {"pure": "Pure D–T", "impure": "D–T with He and Be"},
    "ohmic": {"uniform": "Uniform current density", "weighted": "Conductivity weighted", "disabled": "Disabled"},
    "confinement": {"ipb98": "IPB98(y,2)", "itpa20": "ITPA20"},
    "loss": {"total": "Total thermal loss", "corrected": "Radiation corrected approximation"},
    "threshold": {"martin": "Original Martin", "isotope": "Martin with isotope correction"},
    "comparison": {"total": "Total thermal loss", "separatrix": "Approximate separatrix power"},
}
BASIC_MODELS = {key: next(iter(choices)) for key, choices in MODEL_OPTIONS.items()}
ADVANCED_MODELS = {
    "geometry": "shaped", "density": "radial", "temperature": "radial", "composition": "impure",
    "ohmic": "weighted", "confinement": "itpa20", "loss": "corrected",
    "threshold": "isotope", "comparison": "separatrix",
}
MODEL_INPUTS = {
    "geometry": {"shaped": ["triangularity"], "equivalent": ["triangularity"]},
    "density": {"radial": ["density_exponent", "density_edge_fraction"]},
    "temperature": {"radial": ["temperature_exponent", "temperature_edge_fraction"]},
    "composition": {"impure": ["helium_fraction", "beryllium_fraction"]},
    "ohmic": {"uniform": ["coulomb_logarithm"], "weighted": ["coulomb_logarithm"]},
    "confinement": {"ipb98": ["H98"], "itpa20": ["H20"]},
}

ITPA20 = {
    "coefficient": 0.053, "current": 0.98, "field": 0.22, "density": 0.24,
    "power": -0.669, "radius": 1.71, "triangularity": 0.36,
    "elongation": 0.80, "inverse_aspect_ratio": 0.35, "mass": 0.20,
}
CONFINEMENT_LAWS = {
    "ipb98": ("H98", IPB98, "areal_elongation"),
    "itpa20": ("H20", ITPA20, "volume_elongation"),
}
FIRE_CONSTANTS = {**MODEL_CONSTANTS,
                  "radiation": {"coefficient": BREMSSTRAHLUNG_COEFFICIENT}, "itpa20": ITPA20}
FIRE_REPORT = "https://bp-pub.pppl.gov/pub_report/2002/PPPL-3646.pdf"

# Historical numbers are displayed as references. Only explicitly enabled
# constraint entries participate in the feasibility mask.
FIRE_HISTORY = [
    ["Separatrix κ / δ", "2.0 / 0.7 (double null)"], ["95% flux κ / δ", "1.77 / 0.4"],
    ["Reported cross section", "2.06 m²"], ["Reference flat top", "20 s"],
    ["ICRF heating", "20 MW baseline, 30 MW proposed upgrade"],
    ["Reference pulse ceiling", "200 MW fusion at 20 s (vessel heating)"],
    ["Fusion power / Q / τE", "150 MW / 10 / 1.0 s (Table 1)"],
    ["Greenwald fraction / βN", "0.65 / 1.6 (Table 1)"],
    ["Stored energy / Zeff / loop voltage", "34.5 MJ / 1.4 / 0.185 V"],
    ["Density peaking / peak density", "1.2 / ≈5.3 × 10²⁰ m⁻³"],
    ["Volume average / peak temperatures", "6 keV / 16.5 before, 12 after sawtooth flattening"],
    ["H-mode threshold / margin", "≈25 MW / ≈1.3 (§2)"],
    ["Average neutron wall loading", "≈2 MW/m² at 150 MW fusion (§2)"],
]
CONSTRAINTS = {
    "greenwald": ("Greenwald fraction", "greenwald_fraction", "greenwald_fraction_limit", "", "physics", "Greenwald et al. (1988)", True),
    "beta": ("Normalized beta", "beta_N", "beta_N_limit", "", "physics", "PPPL-3646 §3 scenario screen", True),
    "h_mode": ("H-mode power margin", "h_mode_margin", "h_mode_margin_limit", "", "physics", "Martin and Takizuka (2008)", True),
    "auxiliary": ("Auxiliary heating capacity", "auxiliary_W", "auxiliary_ceiling_MW", "MW", "engineering", "PPPL-3646 §2 ICRF design", True),
    "fusion": ("20 s fusion power ceiling", "fusion_W", "fusion_boundary_MW", "MW", "engineering", "PPPL-3646 §2 vessel heating", True),
    "wall": ("Wall loading ceiling", "wall_loading_W_m2", "wall_loading_limit", "MW/m²", "engineering", "User-specified screen", False),
}
CONSTRAINT_DEFAULTS = {key: row[-1] for key, row in CONSTRAINTS.items()}
CONSTRAINT_CATEGORIES = {"physics": "Physics constraints", "engineering": "Engineering constraints",
                         "regulatory": "Regulatory or administrative constraints"}
FIRE_TARGETS = {
    "fusion_target": {"quantity": "fusion_W", "threshold": 150, "unit": "MW", "name": "Reference fusion power"},
    "gain_target": {"quantity": "Q", "threshold": 10, "unit": "", "name": "Reference fusion gain"},
    "time_target": {"quantity": "confinement_time_s", "threshold": 1, "unit": "s", "name": "Reference confinement time"},
}
for target in FIRE_TARGETS.values():
    target.update(category="target", source="PPPL-3646 Table 1")

FIRE_QUANTITIES = {
    **QUANTITIES,
    "fusion_W": {**QUANTITIES["fusion_W"], "levels": [50, 100, 150, 200, 250]},
    "auxiliary_W": {**QUANTITIES["auxiliary_W"], "levels": [5, 10, 15, 20, 30]},
    "Q": {**QUANTITIES["Q"], "levels": [1, 5, 10, 15, 20]},
    "thermal_energy_J": {**QUANTITIES["thermal_energy_J"], "levels": [10, 20, 35, 50]},
    "reactivity_m3_s": {**QUANTITIES["reactivity_m3_s"], "name": "Effective D–T reactivity"},
    "scaling_power_W": {"name": "Power used in confinement fit", "unit": "MW", "factor": 1e-6, "levels": [20, 35, 50], "color": "#5c6772", "style": "dash"},
    "h_mode_margin": {"name": "H-mode power margin", "unit": "", "factor": 1, "levels": [0.5, 1, 1.5, 2], "color": "#9b781d", "style": "dot"},
    "wall_loading_W_m2": {"name": "Average neutron wall loading", "unit": "MW/m²", "factor": 1e-6, "levels": [0.5, 1, 2, 3], "color": "#806749", "style": "dash"},
    "resistance_ohm": {"name": "Effective plasma resistance", "unit": "nΩ", "factor": 1e9, "levels": [10, 20, 40, 80], "color": "#599166", "style": "solid"},
    "loop_voltage_V": {"name": "Loop voltage", "unit": "V", "factor": 1, "levels": [0.1, 0.2, 0.5, 1], "color": "#658953", "style": "dash"},
    "alpha_heating_fraction": {"name": "Alpha fraction of total loss", "unit": "%", "factor": 100, "levels": [25, 50, 75, 100], "color": "#be7627", "style": "dot"},
    "line_density_m3": {"name": "Central chord electron density", "unit": "10²⁰ m⁻³", "factor": 1e-20, "levels": [2, 4, 6], "color": "#3a8077", "style": "dot"},
    "central_density_m3": {"name": "Central electron density", "unit": "10²⁰ m⁻³", "factor": 1e-20, "levels": [2, 4, 6], "color": "#358367", "style": "solid"},
    "central_temperature_keV": {"name": "Central temperature", "unit": "keV", "factor": 1, "levels": [5, 10, 15, 25], "color": "#3b7780", "style": "solid"},
    "density_weighted_temperature_keV": {"name": "Density-weighted temperature", "unit": "keV", "factor": 1, "levels": [4, 6, 10, 15], "color": "#627a97", "style": "dash"},
}


def validate_fire_config(mode, machine, supplied_models, enforcement, machine_id="fire"):
    """Resolve a submitted FIRE or Custom Tokamak configuration to its active settings."""
    if mode == "basic":
        models = (CUSTOM_BASIC_MODELS if machine_id == "custom" else BASIC_MODELS).copy()
    elif mode == "advanced":
        models = supplied_models.copy()
        for key, choices in MODEL_OPTIONS.items():
            if not isinstance(models[key], str) or models[key] not in choices:
                raise ValueError(f"Unsupported {key} model.")
    else:
        raise ValueError("Physics mode must be basic or advanced.")
    if any(not isinstance(value, bool) for value in enforcement.values()):
        raise ValueError("Constraint enforcement settings must be true or false.")
    model_keys = {key for choices in MODEL_INPUTS.values() for fields in choices.values() for key in fields}
    active = set(FIRE_MACHINE) - model_keys
    for key, model in models.items():
        active.update(MODEL_INPUTS.get(key, {}).get(model, []))
    machine = {key: finite_number(value, key) for key, value in machine.items() if key in active}
    for key, value in machine.items():
        if key.endswith("_fraction"):
            if not 0 <= value <= 1:
                raise ValueError(f"{key} must be between zero and one.")
        elif key == "triangularity":
            if not -1 < value < 1:
                raise ValueError("triangularity must be strictly between -1 and 1.")
        elif key.endswith("_exponent") or key in ("wall_area_m2", "wall_loading_limit", "fusion_boundary_MW"):
            # Zero leaves an optional engineering ceiling unspecified.
            if value < 0:
                raise ValueError(f"{key} must be nonnegative.")
        elif value <= 0:
            raise ValueError(f"{key} must be positive.")
    if machine["major_radius_m"] <= machine["minor_radius_m"]:
        raise ValueError("major_radius_m must exceed minor_radius_m.")
    if 2 * machine.get("helium_fraction", 0) + 4 * machine.get("beryllium_fraction", 0) > 1:
        raise ValueError("Helium and beryllium concentrations leave a negative D–T fuel density.")
    if enforcement["wall"] and machine["wall_loading_limit"] <= 0:
        raise ValueError("Enter a positive wall loading ceiling before enforcing it.")
    if enforcement["fusion"] and machine["fusion_boundary_MW"] <= 0:
        raise ValueError("Enter a positive fusion power ceiling before enforcing it.")
    return {"machine_id": machine_id, "mode": mode, "machine": machine,
            "models": models, "enforcement": enforcement}


# Numerical FIRE geometry and prescribed radial profiles
def fire_geometry(machine, shaped):
    """Use Green's theorem for ∫dA and ∫R dA, and integrate the surface directly."""
    radius = machine["major_radius_m"]
    minor = machine["minor_radius_m"]
    elongation = machine["elongation"]
    delta = machine["triangularity"] if shaped else 0.0
    angle = np.linspace(0, 2 * np.pi, 4097)
    shift = np.arcsin(delta)
    phase = angle + shift * np.sin(angle)
    x = minor * np.cos(phase)
    z = elongation * minor * np.sin(angle)
    dx = -minor * np.sin(phase) * (1 + shift * np.cos(angle))
    dz = elongation * minor * np.cos(angle)
    arc = np.hypot(dx, dz)
    if shaped:
        area = np.trapezoid(x * dz, angle)
        offset_moment = np.trapezoid(0.5 * x**2 * dz, angle)
        volume = 2 * np.pi * (radius * area + offset_moment)
        surface = 2 * np.pi * np.trapezoid((radius + x) * arc, angle)
        perimeter = np.trapezoid(arc, angle)
    else:
        ellipse = elliptical_geometry(machine)
        area, volume, surface, perimeter = (ellipse[key] for key in
            ("cross_section_m2", "volume_m3", "surface_m2", "ellipse_perimeter_m"))
        offset_moment = 0.0
    geometry = {
        "cross_section_m2": area, "volume_m3": volume, "surface_m2": surface, "perimeter_m": perimeter,
        "areal_elongation": area / (np.pi * minor**2),
        "volume_elongation": volume / (2 * np.pi**2 * radius * minor**2),
        "aspect_ratio": radius / minor, "inverse_aspect_ratio": minor / radius,
    }
    if not all(np.isfinite(value) and value > 0 for value in geometry.values()):
        raise ValueError("Machine settings give invalid geometry.")
    geometry.update(triangularity=delta, offset_moment_m3=offset_moment,
                    boundary_R_m=radius + x[::64], boundary_Z_m=z[::64])
    return geometry


def profile_weights(config, geometry, nodes=96):
    """Gauss–Legendre integration on 0–1 plus weightless center and edge samples."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    rho = np.r_[0, (1 + x) / 2, 1]
    chord_weights = np.r_[0, w / 2, 0]
    # Homothetic surfaces have A(ρ) = Aρ² and the relative first moment Mρ³.
    # Differentiate V(ρ) = 2π(R₀Aρ² + Mρ³) to obtain toroidal shell weights.
    area_weights = chord_weights * 2 * rho
    volume_weights = chord_weights * 2 * np.pi * (
        2 * config["machine"]["major_radius_m"] * geometry["cross_section_m2"] * rho
        + 3 * geometry["offset_moment_m3"] * rho**2) / geometry["volume_m3"]
    profiles = {"rho": rho, "volume_weights": volume_weights,
                "area_weights": area_weights, "chord_weights": chord_weights}
    for key in ("density", "temperature"):
        shape = np.ones_like(rho)
        if config["models"][key] == "radial":
            edge = config["machine"][key + "_edge_fraction"]
            exponent = config["machine"][key + "_exponent"]
            if exponent != 0 and edge != 1:
                shape = edge + (1 - edge) * (1 - rho**2)**exponent
                average = shape @ volume_weights
                if average <= 0:
                    raise ValueError(f"The {key} profile is too narrow for the radial integration.")
                shape /= average
        profiles[key] = shape
    return profiles


def fire_composition(machine):
    """Species densities as fractions of electron density."""
    he = machine.get("helium_fraction", 0)
    be = machine.get("beryllium_fraction", 0)
    fuel = 1 - (2 * he + 4 * be)
    deuterium = machine["deuterium_fraction"] * fuel
    tritium = (1 - machine["deuterium_fraction"]) * fuel
    return {"fuel_fraction": fuel, "D": deuterium, "T": tritium, "He": he, "Be": be,
            "ion_fraction": fuel + he + be, "zeff": fuel + 4 * he + 16 * be}


def fire_confinement(line_density, config, geometry):
    """Evaluate K using engineering units. Approximate M_eff by fuel mass."""
    machine, models = config["machine"], config["models"]
    multiplier, coefficients, elongation_key = CONFINEMENT_LAWS[models["confinement"]]
    fuel_mass = 2 * machine["deuterium_fraction"] + 3 * (1 - machine["deuterium_fraction"])
    predictors = {
        "current": machine["plasma_current_MA"], "field": machine["toroidal_field_T"],
        "density": line_density / DENSITY_19, "radius": machine["major_radius_m"],
        "elongation": geometry[elongation_key], "triangularity": 1 + geometry["triangularity"],
        "mass": fuel_mass, "inverse_aspect_ratio": geometry["inverse_aspect_ratio"],
    }
    factor = machine[multiplier] * coefficients["coefficient"]
    for key, predictor in predictors.items():
        if key in coefficients:
            factor = factor * predictor**coefficients[key]
    return factor, coefficients["power"], fuel_mass


def fire_fields(density, temperature, config, geometry, profiles, species):
    """The radial dimension depends only on temperature. Broadcast over density last."""
    machine, models = config["machine"], config["models"]
    volume, area = geometry["volume_m3"], geometry["cross_section_m2"]
    vn, an, chord = (profiles[key] for key in ("volume_weights", "area_weights", "chord_weights"))
    n_shape, t_shape = profiles["density"], profiles["temperature"]
    local_temperature = np.asarray(temperature)[..., None] * t_shape
    within_fit = np.all((local_temperature >= 0.2) & (local_temperature <= 100), axis=-1)

    # At each T, the density dependence of reaction rate and radiation is n̄².
    # Reactivity uses local temperatures, including a domain check at the extrema.
    reactivity = dt_reactivity(local_temperature)
    effective_reactivity = (reactivity @ (n_shape**2 * vn)) / (n_shape**2 @ vn)
    reaction_rate = volume * density**2 * species["D"] * species["T"] * (reactivity @ (n_shape**2 * vn))
    alpha = reaction_rate * ALPHA_MEV * MEV_TO_J
    neutron = reaction_rate * NEUTRON_MEV * MEV_TO_J
    radiation = BREMSSTRAHLUNG_COEFFICIENT * species["zeff"] * density**2 * volume * (
        np.sqrt(local_temperature) @ (n_shape**2 * vn))
    density_weighted_temperature = temperature * ((n_shape * t_shape) @ vn)
    pressure = (1 + species["ion_fraction"]) * density * density_weighted_temperature * KEV_TO_J
    energy = 1.5 * pressure * volume
    line_density = density * (n_shape @ chord)
    current = machine["plasma_current_MA"] * MEGA
    resistivity_scale = np.nan
    conductivity_mean = np.full_like(np.asarray(temperature, dtype=float), np.nan)
    if models["ohmic"] == "disabled":
        resistance = np.full_like(conductivity_mean, np.nan)
        ohmic = np.zeros_like(conductivity_mean)
    else:
        resistivity_scale = SPITZER_COEFFICIENT * species["zeff"] * machine["coulomb_logarithm"]
        ohmic_temperature = local_temperature if models["ohmic"] == "weighted" else np.asarray(temperature)[..., None]
        weights = an if models["ohmic"] == "weighted" else np.ones(1)
        conductivity_mean = (ohmic_temperature**SPITZER_TEMPERATURE_EXPONENT @ weights) / resistivity_scale
        resistance = (volume / area) / (area * conductivity_mean)
        ohmic = current**2 * resistance

    factor, power_exponent, mass = fire_confinement(line_density, config, geometry)
    scaling_power = MEGA * (energy / (MEGA * factor))**(1 / (1 + power_exponent))
    if models["loss"] == "corrected":
        transport, loss = scaling_power, scaling_power + radiation
    else:
        loss, transport = scaling_power, scaling_power - radiation
    auxiliary = loss - alpha - ohmic
    greenwald, beta_t, beta_n, threshold = operating_limits(line_density, pressure, machine, geometry)
    if models["threshold"] == "isotope":
        threshold *= 2 / mass
    comparison = transport if models["comparison"] == "separatrix" else loss
    wall_area = machine["wall_area_m2"] or geometry["surface_m2"]
    raw = {
        "pressure_Pa": pressure, "thermal_energy_J": energy, "reactivity_m3_s": effective_reactivity,
        "alpha_W": alpha, "neutron_W": neutron, "fusion_W": alpha + neutron, "ohmic_W": ohmic,
        "bremsstrahlung_W": radiation, "loss_W": loss, "scaling_power_W": scaling_power,
        "transport_W": transport, "separatrix_W": transport, "auxiliary_W": auxiliary,
        "confinement_time_s": energy / scaling_power, "greenwald_fraction": line_density / greenwald,
        "beta_T": beta_t, "beta_N": beta_n, "lh_threshold_W": threshold,
        "h_mode_margin": comparison / threshold, "h_mode_comparison_W": comparison,
        "wall_loading_W_m2": neutron / wall_area, "alpha_heating_fraction": alpha / loss,
        "line_density_m3": line_density, "central_density_m3": density * n_shape[0],
        "central_temperature_keV": local_temperature[..., 0],
        "density_weighted_temperature_keV": density_weighted_temperature,
    }
    nonfinite = np.zeros(np.broadcast_shapes(np.shape(density), np.shape(temperature)), dtype=bool)
    for value in raw.values():
        nonfinite |= ~np.isfinite(value)
    if models["ohmic"] != "disabled":
        nonfinite |= ~np.isfinite(resistance) | ~np.isfinite(current * resistance)
    unsupported = np.broadcast_to(~within_fit, nonfinite.shape)
    invalid_balance = ~unsupported & ~nonfinite & ((loss <= 0) | (scaling_power <= 0) | (raw["confinement_time_s"] <= 0))
    negative_transport = ~unsupported & ~nonfinite & (transport < 0)
    valid = ~(unsupported | nonfinite | invalid_balance | negative_transport)
    raw.update(resistance_ohm=resistance, loop_voltage_V=current * resistance)
    fields = {key: np.where(valid, value, np.nan) for key, value in raw.items()}
    gain = fusion_gain(fields["fusion_W"], fields["auxiliary_W"], valid)
    fields.update(valid=valid, unsupported_temperature=unsupported, nonfinite=~unsupported & nonfinite,
                  negative_transport=negative_transport, invalid_balance=invalid_balance,
                  Q=gain, undefined_Q=valid & ~np.isfinite(gain), heating_surplus=valid & (auxiliary < 0),
                  alpha_only=valid & (alpha >= loss), h_mode_extrapolation=valid & (comparison < threshold))
    details = {"confinement_factor_s": factor, "fuel_mass_amu": mass, "wall_area_m2": wall_area,
               "greenwald_density_20": greenwald / DENSITY_20, "reaction_rate_s": reaction_rate,
               "conductivity_mean_S_m": conductivity_mean,
               "resistivity_ohm_m": resistivity_scale / temperature**SPITZER_TEMPERATURE_EXPONENT,
               "current_density_A_m2": current / area if models["ohmic"] != "disabled" else np.nan,
               "comparison_power_W": comparison}
    return fields, details


def fire_constraints(config, fields):
    """Return screen metadata, per-screen masks, and configured feasibility."""
    definitions, masks = {}, {}
    feasible = fields["valid"].copy()
    for key, (label, quantity, parameter, unit, category, source, _) in CONSTRAINTS.items():
        if config["machine_id"] == "custom":
            label, source = CUSTOM_CONSTRAINT_TEXT.get(key, (label, source))
        enabled = config["enforcement"][key]
        threshold = config["machine"][parameter] or None
        inequality = ">=" if key == "h_mode" else "<="
        definitions[key] = {"name": label, "quantity": quantity, "threshold": threshold,
                            "inequality": inequality, "unit": unit, "category": category,
                            "source": source, "enabled": enabled}
        if threshold is None:
            masks[key] = np.zeros_like(fields["valid"])
            continue
        threshold_si = threshold / FIRE_QUANTITIES[quantity]["factor"]
        mask = fields[quantity] >= threshold_si if inequality == ">=" else fields[quantity] <= threshold_si
        masks[key] = fields["valid"] & mask
        if enabled:
            feasible &= masks[key]
    return definitions, masks, feasible


def fire_warnings(fields):
    warnings = []
    descriptions = {
        "unsupported_temperature": "Bosch–Hale supports 0.2–100 keV locally. Points with center, edge or sampled temperatures outside that range have no calculated fusion or power balance.",
        "nonfinite": "Some points produced nonfinite values.",
        "negative_transport": "Some points have negative transport in the chosen loss convention.",
        "invalid_balance": "Some points have nonpositive scaling power, total loss or confinement time.",
        "heating_surplus": "Heating surplus: internal heating exceeds total loss. Required auxiliary is signed.",
        "undefined_Q": "Q is undefined where required auxiliary power is zero or negative, or where the ratio is nonfinite.",
        "h_mode_extrapolation": "H-mode extrapolation: the selected comparison power is below the threshold.",
    }
    for key, message in descriptions.items():
        if np.any(fields[key]):
            warnings.append(message)
    return warnings


@lru_cache(maxsize=8)
def fire_setup(machine_settings, model_choices):
    """Reuse fixed geometry and profile quadrature across point requests."""
    machine, models = dict(machine_settings), dict(model_choices)
    if models["geometry"] == "equivalent":
        # Same ellipse equations; κ is replaced by the value giving the
        # poloidal area of the shaped (κ, δ) boundary: κ_eq = A_shaped / (πa²).
        kappa = fire_geometry(machine, True)["areal_elongation"]
        geometry = fire_geometry({**machine, "elongation": kappa}, False)
        geometry["ellipse_elongation"] = kappa
    else:
        geometry = fire_geometry(machine, models["geometry"] == "shaped")
    profiles = profile_weights({"machine": machine, "models": models}, geometry)
    return geometry, profiles, fire_composition(machine)


def fire_solution(config, grid=None, point=None):
    """Use the same model and quadrature for the grid and exact point."""
    machine = config["machine"]
    geometry, profiles, species = fire_setup(tuple(machine.items()), tuple(config["models"].items()))
    if grid is not None:
        temperatures = np.linspace(grid["temperature_min_keV"], grid["temperature_max_keV"], grid["temperature_points"])
        densities = np.linspace(grid["density_min_20"], grid["density_max_20"], grid["density_points"])
        density, temperature = densities[:, None] * DENSITY_20, temperatures[None, :]
    else:
        density, temperature = np.asarray(point["density_20"] * DENSITY_20), np.asarray(point["temperature_keV"])
    with np.errstate(over="ignore", invalid="ignore", divide="ignore", under="ignore"):
        fields, details = fire_fields(density, temperature, config, geometry, profiles, species)
    constraints, masks, feasible = fire_constraints(config, fields)
    add_feasibility(fields, feasible)
    # Keep the cached arrays private so callers can safely modify results.
    returned_geometry = {**geometry, "boundary_R_m": geometry["boundary_R_m"].copy(),
                         "boundary_Z_m": geometry["boundary_Z_m"].copy()}
    result = {"geometry": returned_geometry, "fields": fields, "constraints": constraints, "constraint_masks": masks,
              "consistency": check_power_balance(fields), "warnings": fire_warnings(fields)}
    if grid is not None:
        result.update(temperature_keV=temperatures, density_20=densities)
        return result
    n_profile = density * profiles["density"]
    t_profile = temperature * profiles["temperature"]
    reactivity = dt_reactivity(t_profile)
    with np.errstate(over="ignore", invalid="ignore"):
        result["profiles"] = {**{key: values.copy() for key, values in profiles.items()},
                              "density_20": n_profile / DENSITY_20, "temperature_keV": t_profile,
                              "reactivity_m3_s": reactivity, "reaction_rate_m3_s": (
                                  n_profile**2 * species["D"] * species["T"] * reactivity)}
    result["intermediate"] = {
        **details, **point, **species, "density_peak": profiles["density"][0],
        "temperature_peak": profiles["temperature"][0], "temperature_J": temperature * KEV_TO_J,
        "line_density_20": density * (profiles["density"] @ profiles["chord_weights"]) / DENSITY_20,
        "central_density_20": n_profile[0] / DENSITY_20, "edge_density_20": n_profile[-1] / DENSITY_20,
        "central_temperature_keV": t_profile[0], "edge_temperature_keV": t_profile[-1],
        "ion_density_20": point["density_20"] * species["ion_fraction"],
        "deuterium_density_20": point["density_20"] * species["D"],
        "tritium_density_20": point["density_20"] * species["T"],
        "wall_area_proxy": machine["wall_area_m2"] == 0,
    }
    result["limits"] = masks
    return result


# Custom Tokamak: fictional benchmark machine compared with CFS POPCON
# Independent of FIRE: no FIRE engineering ceilings, targets or pulse limits.
# The equations are the generic FIRE-mode functions above; only inputs differ.
def profile_exponent_for_peaking(machine, key, peaking):
    """Find the exponent that gives X(0)/<X>_vol = peaking on the shaped volume.

    Our radial profile is X ∝ edge + (1 - edge)(1 - ρ²)^exponent. Central
    peaking increases monotonically with the exponent, so bisection is enough.
    """
    geometry = fire_geometry(machine, True)
    models = {"density": "radial", "temperature": "radial"}
    low, high = 0.0, 50.0
    for _ in range(100):
        exponent = 0.5 * (low + high)
        trial = {**machine, key + "_exponent": exponent}
        shape = profile_weights({"machine": trial, "models": models}, geometry)[key]
        if shape[0] < peaking:
            low = exponent
        else:
            high = exponent
    return 0.5 * (low + high)


CUSTOM_PEAKING = {"density": 1.25, "temperature": 1.80}  # X(0)/<X>_vol, matched in CFS
CUSTOM_MACHINE = {
    **DEFAULT_MACHINE, "major_radius_m": 3.0, "minor_radius_m": 1.0,
    "elongation": 1.70, "triangularity": 0.30,  # separatrix values
    "toroidal_field_T": 8.0, "plasma_current_MA": 9.0, "H98": 1.10, "H20": 1.0,
    "deuterium_fraction": 0.5, "coulomb_logarithm": 17.0,  # ln Λ = 17 as in CFS
    "density_exponent": 0.0, "density_edge_fraction": 0.30,
    "temperature_exponent": 0.0, "temperature_edge_fraction": 0.10,
    # Pure D–T for the Assignment 2 comparison. The impurity inputs remain
    # available under "D–T with He and Be" for your own experiments.
    "helium_fraction": 0.0, "beryllium_fraction": 0.0,  # of electron density
    "auxiliary_ceiling_MW": 50.0, "fusion_boundary_MW": 0.0,  # 0 = no ceiling
    "greenwald_fraction_limit": 1.0, "beta_N_limit": 3.0,
    "h_mode_margin_limit": 1.0, "wall_area_m2": 0.0, "wall_loading_limit": 0.0,
}
del CUSTOM_MACHINE["ohmic_heating"]
# Profile exponents that give the reference peaking with edges 0.3 and 0.1:
# about 0.4035 for density and 0.9856 for temperature.
for _key, _peaking in CUSTOM_PEAKING.items():
    CUSTOM_MACHINE[_key + "_exponent"] = profile_exponent_for_peaking(CUSTOM_MACHINE, _key, _peaking)
# Density in 10^20 m^-3 and temperature in keV. Steps of 0.02 and 0.2 put the
# reference point (1.0, 10 keV) on a grid node shared with the CFS run.
CUSTOM_GRID = {"density_min_20": 0.2, "density_max_20": 3.0, "density_points": 141,
               "temperature_min_keV": 2.0, "temperature_max_keV": 25.0, "temperature_points": 116}
CUSTOM_POINT = {"density_20": 1.0, "temperature_keV": 10.0}
# Basic keeps the original Basic formulation but maps the shaped boundary to
# the equal-area ellipse. Advanced uses IPB98 on total loss, like Basic and
# CFS, and the isotope-corrected Martin threshold against separatrix power,
# like CFS. Both use pure D–T. ITPA20, the radiation-corrected loss and the
# impurity model remain selectable.
CUSTOM_BASIC_MODELS = {**BASIC_MODELS, "geometry": "equivalent"}
CUSTOM_ADVANCED_MODELS = {**ADVANCED_MODELS, "composition": "pure", "confinement": "ipb98", "loss": "total"}
CUSTOM_ENFORCEMENT = {**CONSTRAINT_DEFAULTS, "fusion": False}
CUSTOM_CONSTRAINT_TEXT = {
    "beta": ("Normalized beta", "Custom Tokamak screen"),
    "auxiliary": ("Auxiliary heating capacity", "Custom Tokamak: 50 MW absorbed"),
    "fusion": ("Fusion power ceiling", "None specified for the Custom Tokamak"),
}
# Starting contours for the Custom Tokamak comparison: fusion power, required
# auxiliary heating and H-mode margin (margin 1 is also the H-mode screen).
# Q and the other quantities can still be added in Edit POPCON view.
CUSTOM_QUANTITIES = {
    **FIRE_QUANTITIES,
    "fusion_W": {**FIRE_QUANTITIES["fusion_W"], "levels": [50, 100, 200]},
    "auxiliary_W": {**FIRE_QUANTITIES["auxiliary_W"], "levels": [20, 50]},
    "h_mode_margin": {**FIRE_QUANTITIES["h_mode_margin"], "levels": [1, 2]},
    "Q": {**FIRE_QUANTITIES["Q"], "levels": [1, 2, 5, 10]},
}
CUSTOM_PLOT_DEFAULTS = {
    "contours": ["fusion_W", "auxiliary_W", "h_mode_margin"],
    # Greenwald, beta and H-mode screens stay on. The 50 MW ceiling repeats the
    # 50 MW contour, and the P_aux = 0 line and regions are left off for clarity.
    "boundary": {"auxiliary": False, "zero": False},
    "region": {"heating_surplus": False, "h_mode_extrapolation": False},
}
FIRE_MODE_MACHINES = ("fire", "custom")
