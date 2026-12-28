"""Torque ripple: the swing of the torque over 60 electrical degrees, after which it repeats, over its average."""
import math
from concurrent.futures import ThreadPoolExecutor

from sim import frames, losses
from sim.motor import Motor

POSITIONS = 45  # every second mesh step


def torque_ripple(problem, folder):
    answers = {}
    for name, current in problem["currents_A"].items():
        motor = Motor(name, folder, magnet=losses.magnet_for(name))
        d, q = frames.from_current_angle(current, math.radians(problem["current_angle_deg"]))
        steps = list(losses.even_steps(POSITIONS))
        with ThreadPoolExecutor() as pool:
            runs = pool.map(lambda part, motor=motor, d=d, q=q: motor.solve(*(motor.at(d, q, step) for step in part)), (steps[k::4] for k in range(4)))
            torques = [answer.torque() for run in runs for answer in run]
        answers[name] = (max(torques) - min(torques)) / (sum(torques) / len(torques))
    return answers
