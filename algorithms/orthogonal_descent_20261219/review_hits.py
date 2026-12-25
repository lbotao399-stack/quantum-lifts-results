"""Standard-library review of the three decisive rational matrix certificates.

Reads the raw evaluation arrays. Does not import the solvers, SymPy, the
coefficient engine, or any of the determinant projection code.
"""

import itertools
import json
from fractions import Fraction as Q
from pathlib import Path
from math import factorial
from hashlib import sha256

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / name).read_bytes())


def qmatrix(data):
    return [list(map(Q, row)) for row in data]


def check_rows(A, dual, n, width):
    assert len(A) == len(dual) == n + 1 and dual[0] == 1
    assert all(len(row) == width for row in A)
    for v in zip(*A):
        assert sum(x * y for x, y in zip(dual, v)) == 0
    # Eliminate by row operations over Q. All positive tests must be needed.
    B = [r[:] for r in A[1:]]
    for v in B:
        j = next(k for k, x in enumerate(v) if x)
        for w in B:
            if w is not v:
                scale = w[j] / v[j]
                for k in range(width):
                    w[k] -= scale * v[k]


def solve_chain(N, p, order, native, expected):
    start = (order + 1) // 2
    assert len(native) == start
    sums = [Q(0)] * start
    for r, f in enumerate(native, start):
        # Multiply elementary linear factors, keeping all coefficients.
        m = p - r - 3
        power = p + 2 * r + 2 - N
        assert m >= 0 and power >= 0
        a = [1]
        for x in [2] * power + [1] * m:
            a = [i + x * j for i, j in zip(a + [0], [0] + a)]
        scale = Q(f) * 2**m / factorial(m)
        for j in range(1, r + 1):
            scale *= j * (j + 1) * (j + 2)
        for s in range(0, r + 1, 2):
            if r - s < len(a):
                sums[s // 2] += scale * a[r - s]
    assert sums == [1] + [0] * (start - 1)
    assert Q(native[-1]) * expected == Q(-1, 4)


def ninth(row):
    N = row["N"]
    p = N - 12
    assert p == row["p"] and row["cutoff"] == p - 3
    assert row["order"] == 9
    width = N - 17
    cols = row["columns"]
    assert len(set(cols)) == len(cols)
    assert len(row["combinations"]) == width
    for d in row["combinations"]:
        assert set(d) <= set(cols)
    for level, size in (("low", 51), ("top", 7)):
        data = row[level]
        A = []
        assert len(set(data["probes"])) == len(data["matrix"]) == size
        for values in qmatrix(data["matrix"]):
            assert len(values) == len(cols)
            raw = dict(zip(cols, values))
            A.append(
                [sum(Q(f) * raw[k] for k, f in d.items()) for d in row["combinations"]]
            )
        if level == "low":
            assert not any(itertools.chain.from_iterable(A))
        else:
            check_rows(A, list(map(Q, row["dual"])), 6, width)
            assert A == qmatrix(row["final_matrix"])
    expected = {25: Q(-2628159921192960000, 31), 26: Q(-15768959527157760000)}[N]
    assert Q(row["coefficient"]) == expected
    solve_chain(N, p, 9, row["weights"], expected)


def review():
    s = read("first_hit.json")
    t = read("ninth.json")
    for d in (s, t):
        for k, h in d["sha256"].items():
            assert sha256((ROOT / k).read_bytes()).hexdigest() == h
    A = qmatrix([s["pure"]] + s["evaluations"])
    check_rows(A, [Q(1)] + list(map(Q, s["dual"])), 10, 11)
    native = next(i for i in read("upper.json")["cases"] if i["N"] == 19)
    assert s["hit"]["order"] == 7
    expected = Q(73741860864000, 17)
    assert Q(s["hit"]["coefficient"]) == expected
    solve_chain(19, 10, 7, native["native_relation_weights"], expected)
    cases = t["cases"]
    assert [r["N"] for r in cases] == [25, 26]
    for row in cases:
        ninth(row)
    # Single substitutions in a grade-six evaluation, a pure evaluation,
    # an exceptional column and a native weight. No packet on disk is changed.
    row = cases[1]
    for obj, index in [
        (row["low"]["matrix"][0], row["columns"].index("5.")),
        (row["top"]["matrix"][0], row["columns"].index("5.")),
        (row["top"]["matrix"][0], row["columns"].index("8.wwab")),
        (row["weights"], -1),
    ]:
        original = obj[index]
        obj[index] = str(Q(original) + 1)
        try:
            ninth(row)
        except AssertionError:
            pass
        else:
            raise AssertionError("accepted a damaged packet")
        finally:
            obj[index] = original
    ninth(row)
    print(
        "All three coefficient identities and earlier-image duals pass. Four altered packets rejected."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    review()
