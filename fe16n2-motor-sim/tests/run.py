"""Asks the simulation program for the answers one test needs."""
import json
import subprocess


def ask(program, test, timeout_s=1800):
    question = json.dumps({**test.problem, "answers": sorted(test.exact)})
    try:
        result = subprocess.run(program, input=question, capture_output=True, text=True, timeout=timeout_s)
        return json.loads(result.stdout) if result.returncode == 0 else {}
    except (FileNotFoundError, subprocess.TimeoutExpired, json.JSONDecodeError):
        return {}
