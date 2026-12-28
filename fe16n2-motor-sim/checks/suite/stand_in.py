"""Plays the part of the simulation program: looks its answers up in a file. Used to test the tests."""
import json
import sys

with open(sys.argv[1]) as file:
    book = json.load(file)
question = json.load(sys.stdin)
wanted = question.pop("answers")
known = book[json.dumps(question, sort_keys=True)]
print(json.dumps({name: known[name] for name in wanted}))
