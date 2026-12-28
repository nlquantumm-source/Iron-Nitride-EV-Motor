"""Reads the system file. A value without a unit, a source or an origin is refused, never repaired."""
import json
import math
from pathlib import Path

MU0 = 4e-7 * math.pi
SYSTEM_FILE = Path(__file__).resolve().parent.parent / "data/system.json"
ORIGINS = {"printed", "calculated", "measured", "chosen", "inferred"}

LENGTH = {"mm": 1e-3, "m": 1.0}
AREA = {"mm2": 1e-6}
FIELD = {"A/m": 1.0, "kA/m": 1e3}
COUNT, RATIO, PERCENT = {"count": 1.0}, {"ratio": 1.0}, {"percent": 0.01}
ANGLE, CELSIUS = {"deg": math.pi / 180}, {"degC": 1.0}
MASS, DENSITY = {"kg": 1.0}, {"kg/m3": 1.0}

POSITIVE = {
    **dict.fromkeys(["stack_length", "stator_outer_radius", "bore_radius", "rotor_radius", "shaft_radius", "slot_width", "slot_from_radius",
                     "slot_to_radius", "slot_opening", "corner_x", "rib_half", "thickness", "bridge_x", "fillet_rib_inner", "fillet_rib_outer",
                     "fillet_bridge_outer", "fillet_bridge_inner", "magnet_start", "magnet_length"], LENGTH),
    **dict.fromkeys(["slots", "pole_pairs", "conductors_per_slot", "parallel_paths", "series_turns", "coil_pitch"], COUNT),
    **dict.fromkeys(["loss_alpha", "loss_hysteresis", "loss_eddy", "loss_beta", "recoil_permeability"], RATIO),
    **dict.fromkeys(["iron_mass", "copper_mass", "magnet_mass"], MASS),
    **dict.fromkeys(["demagnetized_area_1_percent", "demagnetized_area_5_percent", "magnet_area", "conductor_area"], AREA),
    **dict.fromkeys(["peak_current", "short_circuit_current_20_C", "short_circuit_current_120_C"], {"A": 1.0}),
    "half_angle": ANGLE, "density": DENSITY, "remanence_20_C": {"T": 1.0}, "largest_demagnetization": PERCENT, "voltage": {"V": 1.0},
    "torque": {"Nm": 1.0}, "power": {"kW": 1e3}, "base_speed": {"rpm": 2 * math.pi / 60}, "rms_current_density": {"A/mm2": 1e6},
    "magnet_temperature": CELSIUS, "yield_strength": {"MPa": 1e6}, "stiffness": {"GPa": 1e9}, "conductivity": {"S/m": 1.0},
}
SIGNED = {"bridge_y": LENGTH, "bridge_angle": ANGLE}
CURVES = {"magnetization_curve": (FIELD, {"T": 1.0}), "demagnetization_curve": (FIELD, {"T": 1.0}), "remanence_by_temperature": (CELSIUS, {"T": 1.0}),
          "torque_limit": ({"rpm": 2 * math.pi / 60}, {"Nm": 1.0})}
GROUPS = {"about", "boundary_conditions", "materials", "motors", "geometry", "magnets", "inner", "outer", "operation", "published"}
BOUNDARIES = {"model", "stator_outer_circle", "shaft_circle", "pole_sides", "airgap_circle", "current", "current_angle", "voltage",
              "magnet_temperature"}
PLAIN = {"role", "kind", "state", "magnet_material"}


class Refused(ValueError):
    """The system file breaks a rule."""


def require(condition, where, reason):
    if not condition:
        raise Refused(f"{where}: {reason}")


def number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def factor(units, unit, where):
    require(isinstance(unit, str) and unit in units, where, f"unit {unit!r} is not one of {sorted(units)}")
    return units[unit]


def provenance(entry, where):
    require(isinstance(entry.get("source"), str) and entry["source"].strip(), where, "no source")
    require(entry.get("how") in ORIGINS, where, "'how' must say where the value comes from")
    require(entry["how"] != "measured" or "error" in entry, where, "a measured value needs its error")


def read_number(name, entry, where):
    provenance(entry, where)
    units = POSITIVE.get(name) or SIGNED[name]
    scale = factor(units, entry.get("unit"), where)
    require(number(entry.get("value")), where, "no number")
    require(name in SIGNED or entry["value"] > 0, where, "must be above zero")
    if "error" in entry:
        require(number(entry["error"]) and entry["error"] > 0, where, "the error must be above zero")
    return entry["value"] * scale


def read_curve(name, entry, where):
    provenance(entry, where)
    unit = entry.get("unit")
    require(isinstance(unit, list) and len(unit) == 2, where, "a curve needs two units")
    scales = [factor(units, given, where) for units, given in zip(CURVES[name], unit)]
    points = entry.get("points")
    require(isinstance(points, list) and len(points) > 1, where, "a curve needs at least two points")
    require(all(isinstance(p, list) and len(p) == 2 and all(map(number, p)) for p in points), where, "every point needs two numbers")
    curve = [[x * scales[0], y * scales[1]] for x, y in points]
    pairs = list(zip(curve, curve[1:]))
    require(all(b[0] > a[0] for a, b in pairs), where, "points are out of order")
    if name.endswith("magnetization_curve"):
        require(all(b[1] > a[1] for a, b in pairs), where, "B falls while H rises")
    if name == "magnetization_curve":
        require(curve[0] == [0, 0], where, "must start at zero")
        require(all((b[1] - a[1]) >= 0.999 * MU0 * (b[0] - a[0]) for a, b in pairs), where, "steel magnetizes less than vacuum")
    return curve


def read_boundaries(conditions, where):
    require(isinstance(conditions, dict) and conditions.keys() == BOUNDARIES, where, f"needs exactly {sorted(BOUNDARIES)}")
    for side, entry in conditions.items():
        for part in ("value", "source"):
            require(isinstance(entry, dict) and str(entry.get(part) or "").strip(), f"{where}/{side}", f"no {part}")
    return conditions


def read(document, where="file", names_free=False):
    """Returns the same tree with every entry turned into SI numbers."""
    require(isinstance(document, dict), where, "a group of entries is expected")
    result = {}
    for name, entry in document.items():
        here = f"{where}/{name}"
        if name == "about" or name in PLAIN:
            result[name] = entry
        elif name == "boundary_conditions":
            result[name] = read_boundaries(entry, here)
        elif name in CURVES or name in POSITIVE or name in SIGNED:
            require(isinstance(entry, dict), here, "a value with a unit and a source is expected")
            result[name] = (read_curve if name in CURVES else read_number)(name, entry, here)
        else:
            require(names_free or name in GROUPS, here, "unknown name")
            result[name] = read(entry, here, names_free=name in ("materials", "motors"))
    return result


def load_system(path=SYSTEM_FILE):
    system = read(json.loads(Path(path).read_text()))
    require(GROUPS - {"geometry", "magnets", "inner", "outer", "operation", "published"} <= system.keys(), "file", "a main part is missing")
    return system


def remanence(system, motor_name, temperature=None):
    """The one place that says how strong a motor's magnets are. Without a temperature, the one of its published results counts. A motor
    whose temperature nobody has settled is refused, because a silent 20 degC once made the benchmark 8 % too strong."""
    motor = system["motors"][motor_name]
    magnet = usable_magnet(system, motor["magnet_material"])
    if temperature is None:
        temperature = motor["operation"].get("magnet_temperature")
        require(temperature is not None, motor_name, "say the magnet temperature")
    degrees, strengths = zip(*magnet["remanence_by_temperature"])
    require(degrees[0] <= temperature <= degrees[-1], motor_name, "the magnet's strength is not known at this temperature")
    after = next(k for k in range(1, len(degrees)) if temperature <= degrees[k])
    share = (temperature - degrees[after - 1]) / (degrees[after] - degrees[after - 1])
    return strengths[after - 1] + share * (strengths[after] - strengths[after - 1])


def usable_magnet(system, name):
    """A magnet whose curve has not been inferred yet must not enter a run."""
    magnet = system["materials"][name]
    require("remanence_20_C" in magnet or "demagnetization_curve" in magnet, name, "no magnet curve yet; it is inferred at point 9")
    return magnet
