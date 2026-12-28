"""Point 13, verify and validate: predict two motors that the fit has never seen."""
from tests import thesis
from tests.spec import PhysicsTest, rel, scaled


def tests():
    for motor in thesis.UNSEEN:
        torque, voltage, one, _ = thesis.RESULTS[motor]
        exact = {"torque_Nm": torque, "voltage_V": voltage, "area_1_percent_mm2": one}
        yield PhysicsTest(
            id=f"validation.{motor}", point=13, proves="The inferred curve, not refitted, predicts a motor it has never seen",
            problem={"kind": "motor_performance", "motor": motor, "current_A": thesis.PRINTED[motor][1], "speed_rpm": 5500, "magnet": "inferred"},
            exact=exact, tolerance={"torque_Nm": rel(0.05), "voltage_V": rel(0.05), "area_1_percent_mm2": rel(0.30)},
            mistakes={"current of the main motor used": {"torque_Nm": 0.9 * torque}, "length of the main motor used": scaled(exact, 1.07, "torque_Nm", "voltage_V"),
                      "damage of the whole motor, not one pole": scaled(exact, 8, "area_1_percent_mm2")}, source="Table 7.1")
