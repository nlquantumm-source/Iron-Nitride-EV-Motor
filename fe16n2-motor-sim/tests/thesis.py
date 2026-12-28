"""What the thesis prints (L'Abbate 2022/23), typed here on its own so that a slip in data/system.json is noticed."""
import math

SOURCE = "L'Abbate 2022/23"
MAIN, BENCHMARK = "p4-q2-mod", "L75"
UNSEEN = ("case-1713", "case-7328")
POLES, PAIRS, SLOTS = 8, 4, 48
STATOR_RADIUS, SHAFT_RADIUS = 0.1175, 0.030

# length m, peak current A, RMS current density A/mm2, conductors per slot, iron kg, magnet kg, magnet density kg/m3
PRINTED = {MAIN: (0.145, 555, 15, 4, 34.33, 3.6, 6996),
           "case-1713": (0.135, 666, 17.1, 4, 30.95, 3.34, 6996),
           "case-7328": (0.136, 749, 18.1, 4, 31.35, 2.9, 6996),
           BENCHMARK: (0.075, 717, 33.7, 6, 19.05, 1.12, 7600)}
# torque Nm, voltage V, area demagnetized by more than 1 % and by more than 5 % in mm2 (Table 7.1)
RESULTS = {MAIN: (303, 460, 5.08, 1.08), "case-1713": (311, 394, 4.81, 0.84), "case-7328": (310, 399, 1.53, 0.13)}


def magnet_area_from_mass(motor):
    length, *_, mass, density = PRINTED[motor]
    return mass / density / POLES / length * 1e6


def iron_lost_with_230_mm_stator(motor):
    """Table 4.1 prints a 230 mm stator; the drawing says 235 mm."""
    return math.pi * (STATOR_RADIUS**2 - 0.115**2) * PRINTED[motor][0] * 7600


def winding_factor():
    """Full pitch, two slots per pole and phase, 30 electrical degrees apart."""
    return math.cos(math.radians(15))

# The two NdFeB motors' torque limits in Fig. 4.6 are staircases, because SyR-e tries only a grid of torques (350 Nm in 69 steps) and prints
# the highest one that the motor reaches. The true limit crosses a printed level only where a flat ends, so those corners are read here.
# Speeds in rpm, error about 60 rpm; torque in Nm.
TORQUE_LIMITS = {
    "L75": {5558: 304.3, 10374: 162.3, 10883: 152.2, 11179: 147.1, 11490: 142.0, 11787: 137.0, 12182: 131.9, 12493: 126.8, 12903: 121.7,
            13397: 116.7, 13905: 111.6, 14414: 106.5, 15007: 101.4},
    "L95": {4541: 309.4, 8072: 197.8, 8665: 182.6, 9371: 167.4, 9682: 162.3, 9979: 157.2, 10290: 152.2, 10586: 147.1, 10883: 142.0,
            11179: 137.0, 11589: 131.9, 11984: 126.8, 12394: 121.7, 12888: 116.7, 13397: 111.6, 13905: 106.5, 14513: 101.4, 15120: 96.4},
}

# The iron nitride motor at 555 A and 400 V, Nm by rpm. SyR-e result: corners of the stairs in Fig. 5.22.
MAIN_TORQUE_LIMIT = {
    5571: 304.3, 5789: 299.3, 5998: 294.2, 6291: 284.1, 6702: 268.8, 7104: 253.6, 7589: 233.3, 7908: 223.2, 8092: 218.1, 8310: 213.0, 8603: 202.9, 8812: 197.8, 9206: 187.7, 9415: 182.6, 9717: 172.5, 9918: 167.4, 10311: 162.3, 10521: 157.2, 10831: 152.2,
    11015: 147.1, 11409: 137.0, 11827: 131.9, 12129: 126.8, 12414: 121.7, 12732: 116.7, 13142: 111.6, 13427: 106.5, 13837: 101.4,
    14047: 96.4, 14532: 91.3, 14834: 86.2,
}

# Table 7.2, efficiency by speed in rpm and torque in Nm. 80 and 120 km/h are 6,411 and 9,623 rpm (Table 4.4). Copper loss with its extra loss
# from alternating current, and iron loss times 1.5, are counted (p. 82 and 83).
EFFICIENCY = {
    "L75": {(6411, 20): 0.968, (6411, 30): 0.973, (6411, 40): 0.974, (9623, 20): 0.964, (9623, 30): 0.971, (9623, 40): 0.974},
    "p4-q2-mod": {(6411, 20): 0.918, (6411, 30): 0.939, (6411, 40): 0.952, (9623, 20): 0.891, (9623, 30): 0.919, (9623, 40): 0.932},
}
L95_COPPER_LOSS = (5677.0, 1500.0)  # W at 572 A and 9,623 rpm, steady and extra (Table 4.3)
EIGHT_PIN_LOSS = (2240.0, 928.0)  # W, the 8-pin motor at the 6-pin motor's torque and 9,623 rpm (Table 4.3)
YIELD = 420e6  # Pa, Fig. 3.5
BENCHMARK_RIPPLE = 0.2  # Fig. 7.3a: at full current below the 0.2 contour. Peak to peak over average
MAIN_RIPPLE = (0.4, 0.5)  # Fig. 7.3b: at full current below the 0.5 contour, and no 0.4 contour is drawn
