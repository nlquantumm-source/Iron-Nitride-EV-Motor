"""Physics tests, written before the simulation code. Files are named after the point of the 13-point order that they verify."""
from tests import (point02_system, point04_demagnetization, point04_field, point04_mesh, point06_transforms, point08_reduced,
                   point10_calibration, point12_secondary, point13_validation)

FILES = (point02_system, point04_mesh, point04_field, point04_demagnetization, point06_transforms, point08_reduced,
         point10_calibration, point12_secondary, point13_validation)


def all_tests():
    found = [test for file in FILES for test in file.tests()]
    names = [test.id for test in found]
    repeated = {name for name in names if names.count(name) > 1}
    if repeated:
        raise ValueError(f"test names used twice: {sorted(repeated)}")
    return found
