"""Full replay for the two ninth-order differentials. Python 3.13, SymPy 1.14,
a C++17 compiler with signed 128 bit arithmetic. No files changed by default."""

import json
import os
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

import sympy as sp

import axial_tests as tests
from axial_planes import combinations, independent_columns
from cartan_rank import report
from check_resolvent import independent_rows
from ninth_checks import elementary, extra_bound, gram_check, rank_checks

HERE = Path(__file__).resolve().parent
FILES = [
    "NINTH.md",
    "AXIAL.md",
    "axial_moments.cpp",
    "axial_planes.py",
    "axial_tests.py",
    "ninth_checks.py",
    "verify_ninth.py",
    "upper.json",
    "check_resolvent.py",
    "poles.py",
    "cartan_rank.py",
    "projection.py",
    "RELATIONS.md",
    "LOWER.md",
    "FIRST.md",
    "FIRST_INVISIBLE.md",
    "RESOLVENT.md",
    "../n4_d2_20261219/WARD.md",
]


def cuts():
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "moments"
        run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=signed-integer-overflow",
                str(HERE / "axial_moments.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        data = {}
        for name in ("low", "top"):
            out = check_output([str(exe), name])
            audit = check_output([str(exe), name, "audit"])
            assert out == audit
            data[name] = out.decode("ascii")
    return data


def reduced(p, moments):
    N = p + 12
    space = [report(N, p, r) for r in range(5, 9)]
    assert [(a["upper"], a["lower"]) for a in space] == [
        (1, 0),
        (5, 5),
        (28 if p == 13 else 32, 0),
        (127, 127) if p == 13 else (151, 150),
    ]
    rows = combinations(p)
    cols = sorted(set().union(*(c.keys() for c in rows)))
    keys = [f"{r}.{s}" for r, s in cols]
    reduction = sp.Matrix([[d.get(c, 0) for d in rows] for c in cols])
    assert reduction.rank() == len(rows)
    result = dict(
        N=N,
        p=p,
        cutoff=p - 3,
        space=space,
        columns=keys,
        combinations=[{f"{r}.{s}": str(x) for (r, s), x in d.items()} for d in rows],
    )
    for mode in ("low", "top"):
        low = mode == "low"
        fn = tests.prepare(moments[mode], p, low)
        ev = [tests.evaluate(fn(r, z), r) for r, z in cols]
        probes = sorted(set().union(*(v.keys() for v in ev)))
        M = sp.Matrix([[v.get(i, 0) for v in ev] for i in probes])
        A = M * reduction
        result[mode] = dict(
            probes=[str(q) for q in probes],
            matrix=[list(map(str, row)) for row in M.tolist()],
        )
        if low:
            assert not any(A)
            assert M.rank() >= 9
            result["six_rank_on_selected_columns"] = M.rank()
            continue
        assert probes[0] == (0, (), 0) and A.shape == (7, len(rows))
        assert A[1:, :].rank() == 6
        coeff = -A[1:, :].T.gauss_jordan_solve(A[0, :].T)[0]
        dual = [F(1)] + list(map(F, coeff))
        assert all(
            sum(x * y for x, y in zip(dual, column)) == 0 for column in A.T.tolist()
        )
        assert A.rank() == 6
        nulls = A[1:, :].nullspace()
        assert len(nulls) == len(rows) - 6
        for u in nulls:
            assert not any(A * u)
        result.update(
            final_matrix=[list(map(str, row)) for row in A.tolist()],
            dual=list(map(str, dual)),
            null=[list(map(str, u)) for u in nulls],
        )
    native = next(
        x
        for x in json.loads((HERE / "upper.json").read_bytes())["cases"]
        if x["N"] == N
    )
    independent_rows(native)
    hit = -F(1, 4) / F(native["native_relation_weights"][-1])
    assert hit == {13: F(-2628159921192960000, 31), 14: F(-15768959527157760000)}[p]
    result.update(
        order=9, coefficient=str(hit), weights=native["native_relation_weights"]
    )
    return result


def packet(moments):
    r = rank_checks()
    assert r == independent_columns()
    pure = {}
    for row in moments["top"].splitlines():
        j, mon, k, a, b = row.split()
        if mon == "-":
            pure[int(j), k] = F(a), F(b)
    return dict(
        polarization=r,
        extra=extra_bound(),
        gram_orbits=[gram_check(s) for s in (2, 4, 6)],
        independent_log_checks=elementary(pure),
        moment_tables={
            name: dict(
                sha256=sha256(data.encode()).hexdigest(), lines=len(data.splitlines())
            )
            for name, data in moments.items()
        },
        cases=[reduced(p, moments) for p in (13, 14)],
        sha256={name: sha256((HERE / name).read_bytes()).hexdigest() for name in FILES},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    if sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use no argument to verify or --write to regenerate")
    data = json.dumps(packet(cuts()), indent=2, sort_keys=True) + "\n"
    path = HERE / "ninth.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(data)
    else:
        assert path.read_text() == data
    print(
        "SO(25) S^13 and SO(26) S^14 hit first at d9. Two cut orders, marker tests, all earlier columns and rational duals verified."
    )
