"""Cold G2 reference. Full Chevalley/Taylor construction and filtered elimination."""

import argparse
from collections import Counter
import gc
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
G = ROOT.parent / "g2_d2_20261219"
UNIT = ROOT.parent / "su_windows_20261220"


def common(cap):
    sys.path[:0] = [str(G), str(UNIT)]
    import characters as g
    import colour

    spec = importlib.util.spec_from_file_location("cycles", UNIT / "characters.py")
    c = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(c)
    c.ad = lambda n, k: (g.gauge("G2", k), 0)
    c.LIMIT["G2"] = cap
    colour.moves = lambda b, k: Counter(x for x, i in colour.step(b)).items()
    # Compatibility with the product routines. Six is the maximal basic
    # invariant degree. No type A colour operation is used here.
    colour.N = 6
    g.LIMIT = c.LIMIT
    g.diagrams = c.diagrams
    g.top = lambda *args: None
    g.cochains = c.cochains
    return c


def generate(cap):
    import numpy as np

    c = common(cap)
    from chain import Bundle, pairH, direct, transpose
    from classical import augment, save, zero, checksum
    from products import clearcup
    from field import dir1

    answer = []
    for index, t in enumerate(c.diagrams("G2")):
        d = sum(t)
        a = [i for i, j in c.cochains("G2", t)]
        if not t:
            answer.append(
                dict(t=[], C=[1], H=[1], ranks=[0], stable=[1], products=[0], routes={})
            )
            continue
        h = [0]
        ranks = [0]
        routes = {}
        old = None
        for y in range(1, d + 1):
            new = Bundle(t, y, old.piv if old else {})
            assert sum(new.domain.values()) == a[y]
            r, k = new.rk, new.h
            assert a[y] - r - ranks[-1] == k >= 0
            assert not (k and y % 2), (t, y, k)
            ranks.append(r)
            h.append(k)
            if k:
                R = new.right()
                L = old.left(new.lc)
                assert np.array_equal(pairH(L, R), np.eye(k, dtype="b"))
                assert zero(direct(t, y, R)) and zero(transpose(t, y - 1, L))
                if t == (y,) and y in (2, 6):
                    assert k == {2: 1, 6: 2}[y]
                    Q = R
                    history = dict(basic=y, rank=k)
                else:
                    Q, routes_y = augment(t, y, L, k)
                    assert zero(direct(t, y, Q))
                    history = dict(rank=k, parents=routes_y)
                save(t, y, Q)
                routes[y] = dict(history, digest=checksum(Q))
            new.thin()
            old = new
        assert sum((-1) ** y * x for y, x in enumerate(a)) == sum(h)
        proper = [
            v - int(y in (2, 6) and t == (y,) + (1,) * (d - y)) for y, v in enumerate(h)
        ]
        assert min(proper) >= 0
        answer.append(
            dict(
                t=list(t),
                C=a,
                H=h,
                ranks=ranks,
                stable=h,
                products=proper,
                routes=routes,
            )
        )
        clearcup()
        if index % 16 == 0:
            print(index, t, h, "resident", resource.getrusage(0).ru_maxrss, flush=True)
            gc.collect()
    print("scratch bytes", sum(f.stat().st_size for f in dir1.iterdir() if f.is_file()))
    return answer


def report():
    import numpy
    import flint

    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        numpy.__version__,
        flint.__version__,
        flint.__FLINT_VERSION__,
    )
    files = [ROOT / "reference.py", ROOT / "manifest.py"]
    files += [
        G / s
        for s in [
            "characters.py",
            "colour.py",
            "field.py",
            "field.cpp",
            "linear.py",
            "products.py",
            "first_order.py",
            "young.py",
        ]
    ]
    files += [
        UNIT / s for s in ["characters.py", "classical.py", "chain.py", "insert.cpp"]
    ]
    for path in files:
        print(
            hashlib.sha256(path.read_bytes()).hexdigest(), path.relative_to(ROOT.parent)
        )


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path)
    p.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if args.worker:
        args.worker.write_text(json.dumps(generate(23), sort_keys=True))
        return
    from manifest import save

    report()
    with tempfile.TemporaryDirectory(dir=args.scratch, suffix=".nosync") as tmp:
        d = Path(tmp).resolve()
        cxx = os.getenv("CXX", "c++")
        print(
            subprocess.check_output([cxx, "--version"], text=True).splitlines()[0],
            flush=True,
        )
        subprocess.run(
            [
                cxx,
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-shared",
                str(UNIT / "insert.cpp"),
                "-o",
                str(d / "field.so"),
                *(
                    ["-framework", "Accelerate"]
                    if sys.platform == "darwin"
                    else ["-lopenblas"]
                ),
            ],
            check=True,
        )
        env = dict(os.environ, G2_WORK=str(d), PYTHONHASHSEED="0")
        for key in ("PYTHONOPTIMIZE", "CHECK", "VERBOSE"):
            env.pop(key, None)
        target = d / "result.json"
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-u",
                str(ROOT / "reference.py"),
                "--worker",
                str(target),
            ],
            env=env,
            check=True,
        )
        save("G2", 23, json.loads(target.read_bytes()), args.record)
    print("G2 THROUGH 23 COMPLETE REFERENCE PASSED")


if __name__ == "__main__":
    main()
