"""The non-dimensional form. Lengths are measured in rotor radii, flux density in the steel's saturation, and mu0 carries the rest.

With x = R x', B = Bs B', H = (Bs / mu0) H' and J = Bs / (mu0 R) J', Ampere's law has no constant left: curl' H' = J'.
A motor is then its shape, the material curves in B' and H', and one current group. Its answers are torque and flux linkage groups."""
from sim import inputs
from sim.inputs import MU0

# Powers of metre, kilogram, second and ampere.
METRE, TESLA, PERMEABILITY = (1, 0, 0, 0), (0, 1, -2, -1), (1, 1, -2, -2)
UNITS = {"length": METRE, "flux_density": TESLA, "field_strength": (-1, 0, 0, 1), "current": (0, 0, 0, 1), "current_density": (-2, 0, 0, 1),
         "torque": (2, 1, -2, 0), "flux_linkage": (2, 1, -2, -1), "voltage": (2, 1, -3, -1), "speed": (0, 0, -1, 0)}
# Powers of rotor radius, saturation flux density, mu0, stack length over rotor radius, and speed in each scale.
SCALES = {"length": (1, 0, 0, 0, 0), "flux_density": (0, 1, 0, 0, 0), "field_strength": (0, 1, -1, 0, 0), "current": (1, 1, -1, 0, 0),
          "current_density": (-1, 1, -1, 0, 0), "torque": (3, 2, -1, 1, 0), "flux_linkage": (2, 1, 0, 1, 0), "voltage": (2, 1, 0, 1, 1),
          "speed": (0, 0, 0, 0, 1)}
SCALE_UNITS = (METRE, TESLA, PERMEABILITY, (0, 0, 0, 0), UNITS["speed"])


def leftover_unit(kind):
    return tuple(unit - sum(power * scale[k] for power, scale in zip(SCALES[kind], SCALE_UNITS)) for k, unit in enumerate(UNITS[kind]))


class Scaling:
    def __init__(self, system, name):
        motor = system["motors"][name]
        g, self.operation = motor["geometry"], motor["operation"]
        h, b = system["materials"]["NO27"]["magnetization_curve"][-1]
        self.bases = (g["rotor_radius"], b - MU0 * h, MU0, g["stack_length"] / g["rotor_radius"], self.operation.get("base_speed", 1.0))

    def scale(self, kind):
        result = 1.0
        for base, power in zip(self.bases, SCALES[kind]):
            result *= base**power
        return result

    def without_units(self, kind, value):
        return value / self.scale(kind)

    def with_units(self, kind, value):
        return value * self.scale(kind)


def quantities(motor):
    """Every number of a motor that has a unit, with its kind."""
    g, operation, published = motor["geometry"], motor["operation"], motor["published"]
    found = [("length", value) for name, value in g.items() if inputs.POSITIVE.get(name) is inputs.LENGTH]
    found += [("length", value) for layer in motor["magnets"].values() for name, value in layer.items()
              if (inputs.POSITIVE.get(name) or inputs.SIGNED[name]) is inputs.LENGTH]
    slot_current = operation["peak_current"] * g["conductors_per_slot"] / g["parallel_paths"]
    found += [("current", slot_current), ("current_density", operation["peak_current"] / g["parallel_paths"] / g["conductor_area"])]
    found += [(kind, published[kind]) for kind in ("torque", "voltage") if kind in published]
    return found


def per_unit_round_trip(problem):
    system = inputs.load_system()
    scaling = Scaling(system, problem["motor"])
    values = quantities(system["motors"][problem["motor"]])
    worst = 0.0
    for kind, value in values:
        reduced = scaling.without_units(kind, value)
        if not 1e-6 < abs(reduced) < 1e3:
            raise RuntimeError(f"the scale of {kind} does not fit the motor")
        worst = max(worst, abs(scaling.with_units(kind, reduced) / value - 1))
    return {"largest_difference_share": worst, "groups_with_a_unit": sum(any(leftover_unit(kind)) for kind in UNITS)}
