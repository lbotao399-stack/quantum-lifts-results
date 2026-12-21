"""Verify the three registered tests, the independent tensor averages and all trace forms."""

import hashlib
import json
import platform
from fractions import Fraction
from pathlib import Path
import sys

import flint
import sympy as sy

import angular
import conditional
import frames
import radial
import three

ROOT = Path(__file__).resolve().parent


def mixed():
    answers = []
    for x, y, a, b in conditional.PROBES:
        values = [conditional.angular(x, y, a, b, g) for g in "BC"] + [
            frames.real_frame(x, y, a, b),
            frames.complex_frame(x, y, a, b),
        ]
        assert len(set(values)) == 1
        print("two directions", len(x), a, b, *values, flush=True)
        answers.append(dict(x=x, y=y, a=a, b=b, joint=str(values[0])))
    for n in [3, 4, 5]:
        for g in "BC":
            e = (1,) + (0,) * (n - 1)
            f = (0, 1) + (0,) * (n - 2)
            for a, b in [(2, 0), (2, 2), (4, 2)]:
                v = conditional.angular(e, f, a, b, g)
                assert v == three.integrate(
                    n, g, (1,) * a + (2,) * b, (1,) * a + (2,) * b
                )
                if a + b == 2:
                    assert v == Fraction(1, n * (2 * n + 1))
            for k in (1, 3, 5):
                assert conditional.angular(e, f, k, 2, g) == 0
    return answers


def verify():
    result = {"two_directions": mixed()}
    n = sy.Symbol("n")
    kernels = angular.ordered(n)
    u, h = angular.unitary(n)
    kernels["A"] = (u, [], h)
    norms = {}
    for g in ("B", "C", "A"):
        d = n**2 - 1 if g == "A" else n * (2 * n + 1)
        norm, data = radial.compute(g, n)
        k, ordered, ranks = kernels[g]
        assert sy.cancel(norm * d**3 * k - 18) == 0
        norms[g] = norm
        data.update(
            determinant_average=str(k),
            first_average=str(k.subs(n, data["first_rank"])),
            ordered_112233_112323_122331=list(map(str, ordered)),
            orbital_ranks=ranks,
        )
        result[g] = data
        print(
            g,
            "angular",
            data["first_average"],
            "ratio",
            data["first_ratio"],
            "ranks",
            ranks,
            flush=True,
        )
    diff = sy.factor(norms["B"] - norms["C"])
    by = sy.factor(norms["B"] / norms["C"])
    for poly in sy.fraction(diff):
        f = sy.Poly(poly.subs(n, n + 3), n)
        assert f.nth(0) > 0 and min(f.all_coeffs()) >= 0
    assert by.subs(n, 3) == sy.Rational(413, 400)
    assert norms["A"].subs(n, 4) == sy.Rational(84, 65)
    result["difference"] = str(diff)
    result["quotient"] = str(by)
    print("SO(7) / Sp(3)", by.subs(n, 3), "SO - Sp", diff)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert sys.argv[1:] in ([], ["--write"])
    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        "python-flint",
        flint.__version__,
        "sympy",
        sy.__version__,
    )
    for f in [ROOT / "REGISTRATION.md", *sorted(ROOT.glob("*.py"))]:
        pin = hashlib.sha256(f.read_bytes()).hexdigest()
        if f.suffix == ".md":
            assert (
                pin
                == "1b24707f425af54c11465581f8315e1d782749fb498fcfd02cf06dbef3847b86"
            )
        print(pin, f.name)
    text = json.dumps(verify(), indent=2, sort_keys=True) + "\n"
    f = ROOT / "results.json"
    if sys.argv[1:]:
        f.write_text(text)
    assert f.read_text() == text
    print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
