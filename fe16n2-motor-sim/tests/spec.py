"""What a physics test is. A test holds the right answers before any simulation code exists."""
import math
from dataclasses import dataclass, field


@dataclass(frozen=True)
class Tolerance:
    amount: float
    relative: bool = True

    def accepts(self, value, exact):
        if not (isinstance(value, (int, float)) and math.isfinite(value)):
            return False
        scale = abs(exact) if self.relative else 1.0
        return abs(value - exact) <= self.amount * scale

    def text(self):
        return f"within {self.amount:.3g}" + (" of the value" if self.relative else " absolute")


def rel(amount):
    return Tolerance(amount)


def absolute(amount):
    return Tolerance(amount, relative=False)


@dataclass(frozen=True)
class PhysicsTest:
    id: str
    point: int
    proves: str
    problem: dict
    exact: dict
    tolerance: dict
    mistakes: dict
    second_method: dict = field(default_factory=dict)
    second_tolerance: float = 1e-3
    source: str = "closed form"

    def failures(self, answers):
        missing_or_wrong = [name for name, value in self.exact.items()
                            if not self.tolerance[name].accepts(answers.get(name), value)]
        return missing_or_wrong + sorted(answers.keys() - self.exact.keys())

    def problems_with_the_test(self):
        found = []
        if self.exact.keys() != self.tolerance.keys():
            found.append("every answer needs exactly one tolerance")
            return found
        if self.failures(self.exact):
            found.append("the right answer is rejected")
        if not self.failures({}):
            found.append("an empty answer is accepted")
        if not self.mistakes:
            found.append("no deliberate mistake")
        for mistake, answers in self.mistakes.items():
            if not self.failures({**self.exact, **answers}):
                found.append(f"mistake not caught: {mistake}")
        for name, value in self.second_method.items():
            if not math.isclose(value, self.exact[name], rel_tol=self.second_tolerance, abs_tol=1e-12):
                found.append(f"second method disagrees on {name}: {value:.6g} against {self.exact[name]:.6g}")
        return found


def scaled(exact, factor, *names):
    return {name: exact[name] * factor for name in names or exact}
