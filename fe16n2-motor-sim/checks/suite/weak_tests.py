"""Feeds deliberately weak physics tests to the test checker and counts how many it rejects."""
import sys

from tests.spec import PhysicsTest, absolute, rel

SOUND = {"id": "sound", "point": 0, "proves": "", "problem": {}, "exact": {"B": 1.0}, "tolerance": {"B": rel(0.01)},
         "mistakes": {"half": {"B": 0.5}}, "second_method": {"B": 1.0}}
WEAK = {
    "limit too loose to notice the mistake": {"tolerance": {"B": rel(0.9)}},
    "no deliberate mistake": {"mistakes": {}},
    "answer without a tolerance": {"tolerance": {}},
    "second method disagrees": {"second_method": {"B": 1.1}},
    "right answer is not a number": {"exact": {"B": float("nan")}},
    "tolerance for an answer that does not exist": {"tolerance": {"B": rel(0.01), "H": absolute(1)}},
}

if len(sys.argv) > 1 and sys.argv[1] == "one_weak_test_made_sound":
    WEAK["no deliberate mistake"] = {}
rejected = sum(bool(PhysicsTest(**{**SOUND, **change}).problems_with_the_test()) for change in WEAK.values())
print("METRIC weak_tests_missed", len(WEAK) - rejected)
print("METRIC sound_test_rejected", len(PhysicsTest(**SOUND).problems_with_the_test()))
