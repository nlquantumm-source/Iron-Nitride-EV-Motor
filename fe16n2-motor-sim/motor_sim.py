#!/usr/bin/env python3
"""The simulation program. Reads one problem as JSON on standard input and prints the wanted answers as JSON."""
import json
import sys
import tempfile
from pathlib import Path

from sim import calibration, examples, fast, frames, inputs, limits, losses, motor, operation, plate, reduced, ripple, scaling, system, temperature


def load_inputs(problem):
    try:
        document = inputs.read(problem["document"])
    except inputs.Refused:
        return {"accepted": 0}
    return {"accepted": 1, "rotor_radius_m": document.get("rotor_radius"),
            "first_H_A_per_m": document.get("demagnetization_curve", [[None]])[0][0]}


def system_facts(problem):
    name = problem["motor"]
    return system.facts(system.changed(inputs.load_system(), name, problem.get("change", {})), name)


def steel_facts(problem):
    return system.steel_facts(inputs.load_system()["materials"][problem["material"]])


def magnet_ready(problem):
    try:
        inputs.usable_magnet(inputs.load_system(), problem["material"])
    except inputs.Refused:
        return {"usable": 0}
    return {"usable": 1}


def magnet_strengths(problem):
    name, document = problem["motor"], inputs.load_system()
    with tempfile.TemporaryDirectory() as folder:
        material = motor.Motor(name, Path(folder)).magnet_material()
    return {"field_solver_T": float(material.split()[1]), "closed_form_T": reduced.Circuit(document, name).remanence}


def magnet_temperature_refused(problem):
    name, document = problem["motor"], inputs.load_system()

    def refused(temperature=None):
        try:
            inputs.remanence(document, name, temperature)
        except inputs.Refused:
            return 1
        return 0

    too_hot = refused(problem["too_hot_C"])
    del document["motors"][name]["operation"]["magnet_temperature"]
    return {"refused_unstated": refused(), "refused_too_hot": too_hot}


SOLVERS = {"load_inputs": load_inputs, "system_facts": system_facts, "steel_facts": steel_facts, "magnet_ready": magnet_ready, "magnet_strengths": magnet_strengths,
           "magnet_temperature_refused": magnet_temperature_refused,
           "dq_transform": frames.dq_transform, "dq_torque": frames.dq_torque, "current_angle": frames.current_angle,
           "dq_voltage": frames.dq_voltage, "per_unit_round_trip": scaling.per_unit_round_trip,
           **{solver.__name__: solver for solver in (reduced.design_equations, reduced.electric_loading, reduced.magnet_withstand,
                                                     reduced.best_current_angle, reduced.steady_short_circuit, limits.known_motor_torque_limits, temperature.known_range,
                                                     losses.copper_loss, losses.eddy_sheet, losses.steel_loss, losses.hysteresis_loops, losses.conductor_layers, losses.winding_losses,
                                                     losses.raised_hysteresis, losses.winding_current, losses.rotor_steps)}}
FIELD_SOLVERS = {solver.__name__: solver for solver in (
    examples.round_wire, examples.ring_around_wire, examples.cylinder_in_field, examples.magnet_cylinder, examples.steel_tangent,
    examples.ring_magnet_history, examples.magnet_block_rotated, motor.current_sheets,
    reduced.motor_reduced_against_field, reduced.motor_reduced_linear,
    calibration.infer_curve_from_made_up_results, calibration.fit_reads, calibration.benchmark_magnet, fast.calibrated_model_errors, fast.motor_sensitivity,
    operation.motor_short_circuit, operation.motor_demagnetization, limits.motor_torque_limits, limits.flux_map_errors, limits.operating_points,
    temperature.hidden_temperature, temperature.solved_at_the_estimate, temperature.method_error_carried, plate.spinning_disc, plate.rotor_stress_checks, plate.rib_stress, plate.heated_slab, losses.motor_efficiency, losses.loss_settled, ripple.torque_ripple,
    *(value for name, value in vars(motor).items() if name.startswith("motor_")))}


def motor_performance(problem, folder):
    return (calibration.motor_fits_main if problem.get("magnet") == "inferred" else operation.motor_performance)(problem, folder)


FIELD_SOLVERS["motor_performance"] = motor_performance


def solve(problem):
    kind = problem["kind"]
    if kind in SOLVERS:
        return SOLVERS[kind](problem)
    if kind not in FIELD_SOLVERS:
        sys.exit(f"cannot solve {kind} yet")
    with tempfile.TemporaryDirectory() as folder:
        return FIELD_SOLVERS[kind](problem, Path(folder))


def main():
    problem = json.load(sys.stdin)
    answers = solve(problem)
    print(json.dumps({name: answers[name] for name in problem["answers"]}))


if __name__ == "__main__":
    main()
