"""Misbehaves on purpose, so the checker can prove that it notices."""
import sys
import time

behaviour = sys.argv[1] if len(sys.argv) > 1 else "good"
if behaviour == "crash":
    print("METRIC answer 42")
    sys.exit(3)
if behaviour == "hang":
    time.sleep(60)
if behaviour != "silent":
    print("METRIC answer", {"nan": "nan", "wrong": "43"}.get(behaviour, "42"))
if behaviour == "unjudged":
    print("METRIC surprise 1")
