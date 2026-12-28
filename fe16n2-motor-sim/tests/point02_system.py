"""Points 1 and 2, system and boundary conditions: bad input is refused, and the thesis's own numbers do not contradict the file."""
import copy

from tests import thesis
from tests.spec import PhysicsTest, absolute, rel

SOURCED = {"how": "printed", "source": "test"}
GOOD = {
    "rotor_radius": {"value": 93.1, "unit": "mm", **SOURCED},
    "shaft_radius": {"value": 30.0, "unit": "mm", "how": "measured", "error": 0.2, "source": "test"},
    "demagnetization_curve": {"unit": ["kA/m", "T"], **SOURCED, "points": [[-216, 0.0], [-150, 0.79], [0, 1.0]]},
    "magnetization_curve": {"unit": ["A/m", "T"], **SOURCED, "points": [[0, 0.0], [100, 1.0], [1000, 1.5], [10000, 1.8]]},
    "boundary_conditions": {side: {"value": "test", "source": "test"} for side in (
        "model", "stator_outer_circle", "shaft_circle", "pole_sides", "airgap_circle", "current", "current_angle", "voltage", "magnet_temperature")},
}


def changed(entry, **values):
    document = copy.deepcopy(GOOD)
    document[entry].update(values)
    return document


def without(entry, name):
    document = copy.deepcopy(GOOD)
    del document[entry][name]
    return document


REFUSED = {
    "value_without_source": ("A number with no source is refused", without("rotor_radius", "source")),
    "empty_source": ("An empty source is refused", changed("rotor_radius", source="")),
    "value_without_origin": ("A number that does not say if it was printed, measured or chosen is refused", without("rotor_radius", "how")),
    "guessed_value": ("A value marked as a guess is refused", changed("rotor_radius", how="guessed")),
    "measured_without_error": ("A value measured from a picture is refused without its error", without("shaft_radius", "error")),
    "missing_value": ("A missing value stops the run and is not filled in", changed("rotor_radius", value=None)),
    "missing_unit": ("A number with no unit is refused", without("rotor_radius", "unit")),
    "unknown_unit": ("A unit the loader does not know is refused", changed("rotor_radius", unit="furlong")),
    "wrong_kind_of_unit": ("A length given in tesla is refused", changed("rotor_radius", unit="T")),
    "not_a_number": ("Text where a number belongs is refused", changed("rotor_radius", value="93.1")),
    "negative_length": ("A negative radius is refused", changed("rotor_radius", value=-93.1)),
    "unknown_name": ("A misspelled entry is refused, not ignored", {**GOOD, "rotor_radios": GOOD["rotor_radius"]}),
    "curve_out_of_order": ("A B-H curve with points out of order is refused",
                           changed("demagnetization_curve", points=[[-150, 0.79], [-216, 0.0], [0, 1.0]])),
    "curve_falling": ("A B-H curve where B falls as H rises is refused",
                      changed("magnetization_curve", points=[[0, 0.0], [100, 1.0], [1000, 0.9]])),
    "curve_below_vacuum": ("Steel that magnetizes less than vacuum is refused",
                           changed("magnetization_curve", points=[[0, 0.0], [1e6, 0.5]])),
    "curve_single_point": ("A curve with one point is refused", changed("magnetization_curve", points=[[0, 0.0]])),
    "boundary_missing": ("A run without a condition on every boundary is refused", without("boundary_conditions", "pole_sides")),
    "boundary_without_source": ("A boundary condition with no reason is refused",
                                changed("boundary_conditions", pole_sides={"value": "test"})),
}

MISFITS = {
    "layers_overlap": ("Magnet layers that run into each other", thesis.MAIN, {"magnets/outer/corner_x": 0.076}),
    "pocket_through_rim": ("A magnet pocket that breaks through the rotor surface", thesis.MAIN, {"magnets/inner/bridge_x": 0.0925}),
    "magnet_too_long": ("A magnet longer than its pocket", "case-7328", {"magnets/inner/magnet_length": 0.024}),
    "corners_overlap": ("Rounded corners too large for their edge, so that the pocket outline crosses itself", "case-7328",
                        {"magnets/inner/fillet_bridge_outer": 0.0025}),
    "no_airgap": ("A rotor that touches the stator", thesis.BENCHMARK, {"geometry/rotor_radius": 0.07735}),
    "copper_does_not_fit": ("Conductors too large for the slot", thesis.MAIN, {"geometry/conductor_area": 20e-6}),
}


def loading_tests():
    yield PhysicsTest(
        id="inputs.good_file_accepted", point=2, proves="A complete, sourced file is accepted and converted to SI units",
        problem={"kind": "load_inputs", "document": GOOD},
        exact={"accepted": 1, "rotor_radius_m": 0.0931, "first_H_A_per_m": -216e3},
        tolerance={"accepted": absolute(0), "rotor_radius_m": absolute(1e-15), "first_H_A_per_m": absolute(1e-6)},
        mistakes={"refuses everything": {"accepted": 0}, "millimetres kept as metres": {"rotor_radius_m": 93.1},
                  "kA/m kept as A/m": {"first_H_A_per_m": -216}},
        source="definition")
    for name, (proves, document) in REFUSED.items():
        yield PhysicsTest(
            id=f"inputs.{name}", point=2, proves=proves, problem={"kind": "load_inputs", "document": document},
            exact={"accepted": 0}, tolerance={"accepted": absolute(0)},
            mistakes={"accepts the bad file": {"accepted": 1}}, source="rule: no guessed values")
    for material, usable, proves in (("GEN2", 0, "The iron nitride magnet cannot enter a run before its curve is inferred"),
                                     ("N42UH", 1, "The benchmark's NdFeB magnet is ready to use")):
        yield PhysicsTest(
            id=f"inputs.magnet_{material}", point=2, proves=proves, problem={"kind": "magnet_ready", "material": material},
            exact={"usable": usable}, tolerance={"usable": absolute(0)}, mistakes={"the opposite": {"usable": 1 - usable}},
            source="rule: no guessed values")


def temperature_tests():
    strong = {"field_solver_T": 1.153, "closed_form_T": 1.153}
    yield PhysicsTest(
        id="system.one_magnet_temperature", point=2, proves="Every model of the benchmark uses magnets at the one temperature that the system file names",
        problem={"kind": "magnet_strengths", "motor": thesis.BENCHMARK}, exact=strong, tolerance={name: absolute(0.001) for name in strong},
        mistakes={"cold magnets in both": {"field_solver_T": 1.31, "closed_form_T": 1.31}, "cold magnets in one": {"closed_form_T": 1.31}},
        source="Fig. 3.6 at 120 degC. Added after a silent 20 degC made the torque 8 % too high")
    yield PhysicsTest(
        id="system.no_silent_temperature", point=2, proves="A magnet without a stated temperature, or outside its measured range, cannot enter a run",
        problem={"kind": "magnet_temperature_refused", "motor": thesis.BENCHMARK, "too_hot_C": 250}, exact={"refused_unstated": 1, "refused_too_hot": 1},
        tolerance={"refused_unstated": absolute(0), "refused_too_hot": absolute(0)},
        mistakes={"falls back to 20 degC": {"refused_unstated": 0}, "extrapolates": {"refused_too_hot": 0}}, source="rule: no guessed values")

def consistency_tests():
    main = {"magnet_area_mm2": 443.58, "iron_between_layers_mm": 3.0, "airgap_mm": 0.7}
    yield PhysicsTest(
        id="system.main_motor_sizes", point=2, proves="Dimensions printed on the drawings give the magnet area, iron path and airgap stated elsewhere",
        problem={"kind": "system_facts", "motor": thesis.MAIN}, exact=main,
        tolerance={"magnet_area_mm2": rel(2e-3), "iron_between_layers_mm": absolute(0.05), "airgap_mm": absolute(1e-6)},
        mistakes={"inner magnet 0.1 mm thinner": {"magnet_area_mm2": 443.58 - 2 * 17.0 * 0.1},
                  "outer layer 0.1 mm off": {"iron_between_layers_mm": 2.92}, "diameters taken as radii": {"airgap_mm": 1.4}},
        second_method={"magnet_area_mm2": 2 * (17.0 * 10.5 + 8.8 * 4.9), "airgap_mm": (187.6 - 186.2) / 2},
        source="p. 64, p. 57 and Fig. 6.13")
    for motor in (*thesis.UNSEEN, thesis.BENCHMARK):
        area = thesis.magnet_area_from_mass(motor)
        yield PhysicsTest(
            id=f"system.magnet_area_{motor}", point=2, proves="Magnets measured from the picture have the area that the stated magnet mass needs",
            problem={"kind": "system_facts", "motor": motor}, exact={"magnet_area_mm2": area}, tolerance={"magnet_area_mm2": rel(0.03)},
            mistakes={"outer magnets missing": {"magnet_area_mm2": 0.8 * area}, "picture scale 2.7 % off": {"magnet_area_mm2": 1.055 * area}},
            source="Tables 4.7 and 7.3; iron nitride density from the main motor's own mass and area")
    for motor, (length, current, density, conductors, iron, *_) in thesis.PRINTED.items():
        yield PhysicsTest(
            id=f"system.iron_mass_{motor}", point=2, proves="The drawn steel weighs what the thesis states, which needs a 235 mm stator and not 230 mm",
            problem={"kind": "system_facts", "motor": motor}, exact={"iron_mass_kg": iron}, tolerance={"iron_mass_kg": rel(0.04)},
            mistakes={"230 mm stator of Table 4.1": {"iron_mass_kg": iron - thesis.iron_lost_with_230_mm_stator(motor)},
                      "slots not cut out": {"iron_mass_kg": 1.15 * iron}}, source="Table 7.3")
        turns = thesis.SLOTS * conductors / 12
        yield PhysicsTest(
            id=f"system.turns_{motor}", point=2, proves="Pins, slots and parallel paths give the number of turns in series",
            problem={"kind": "system_facts", "motor": motor}, exact={"series_turns_from_winding": turns, "series_turns_error": 0},
            tolerance={"series_turns_from_winding": absolute(0), "series_turns_error": absolute(0)},
            mistakes={"1 path": {"series_turns_from_winding": 2 * turns}, "4 paths": {"series_turns_from_winding": turns / 2},
                      "file states other turns": {"series_turns_error": 8}},
            source="Tables 4.2, 4.8 and 5.3. Page 28 prints 16 turns for the 6-pin motor, which its own table contradicts")
        if motor != thesis.BENCHMARK:
            yield PhysicsTest(
                id=f"system.current_density_{motor}", point=2, proves="Current over the conductor area measured in the picture gives the stated current density",
                problem={"kind": "system_facts", "motor": motor}, exact={"current_density_A_per_mm2": density},
                tolerance={"current_density_A_per_mm2": rel(0.06)},
                mistakes={"1 path": {"current_density_A_per_mm2": 2 * density}, "4 paths": {"current_density_A_per_mm2": density / 2},
                          "peak current used as RMS": {"current_density_A_per_mm2": density * 2**0.5}}, source="Table 5.3, pp. 74 and 75")
        yield PhysicsTest(
            id=f"system.parts_fit_{motor}", point=2, proves="No pocket, magnet, conductor or slot leaves its place or touches another",
            problem={"kind": "system_facts", "motor": motor}, exact={"parts_out_of_place": 0}, tolerance={"parts_out_of_place": absolute(0)},
            mistakes={"one part out of place": {"parts_out_of_place": 1}}, source="definition")
    for name, (what, motor, change) in MISFITS.items():
        yield PhysicsTest(
            id=f"system.notices_{name}", point=2, proves=f"{what}: noticed",
            problem={"kind": "system_facts", "motor": motor, "change": change}, exact={"fits": 0}, tolerance={"fits": absolute(0)},
            mistakes={"not noticed": {"fits": 1}}, source="definition")
    yield PhysicsTest(
        id="system.steel_curve", point=2, proves="The datasheet curve meets the thesis's own plot, and saturated steel gains field only as air does",
        problem={"kind": "steel_facts", "material": "NO27"}, exact={"B_at_10_kA_per_m_T": 1.771, "end_slope_over_mu0": 1.0},
        tolerance={"B_at_10_kA_per_m_T": absolute(0.02), "end_slope_over_mu0": absolute(1e-3)},
        mistakes={"H in kA/m": {"B_at_10_kA_per_m_T": 0.0}, "a grade 3 % stronger": {"B_at_10_kA_per_m_T": 1.824},
                  "curve cut off flat": {"end_slope_over_mu0": 0.0}}, source="Fig. 3.5 against the Tata NO27-1400H datasheet")


def tests():
    yield from loading_tests()
    yield from consistency_tests()
    yield from temperature_tests()
