"""Sends every physics test through the real question-and-answer path, to a stand-in that knows the answers."""
import json
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from tests import all_tests
from tests.run import ask

factor = 1.1 if "answers_10_percent_high" in sys.argv else 1.0
tests = all_tests()
book = {}
for test in tests:
    book.setdefault(json.dumps(test.problem, sort_keys=True), {}).update({k: v * factor for k, v in test.exact.items()})
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder) / "answers.json"
    path.write_text(json.dumps(book))
    program = [sys.executable, "-I", str(Path(__file__).with_name("stand_in.py")), str(path)]
    with ThreadPoolExecutor(2) as pool:
        failed = [test.id for test, answers in zip(tests, pool.map(lambda t: ask(program, t), tests)) if test.failures(answers)]
print("METRIC right_answers_rejected", len(failed))
print(*failed, sep="\n", file=sys.stderr)
