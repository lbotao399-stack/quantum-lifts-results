"""Rebuild four highest multiplicities and two independent radial projections."""

from collections import defaultdict
from hashlib import sha256
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import edges
import exterior
import harmonic

HERE = Path(__file__).resolve().parent
ENGINE = HERE.parent / "frontier_20261220"


def digest(v):
    return sha256(
        json.dumps(v, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def targets(p):
    high = {}
    for t in edges.singlet(p):
        n = len(t)
        j = sum(x >= 2 for x in t)
        f = [max(x - 2, 0) for x in (t + (0, 0, 0))[:3]]
        if n == j and f == [p - n] * 3:
            high[t] = p - n
    expected = {(2,) * p: 0}
    for r in range(1, p - 2):
        expected[(r + 2,) * 3 + (2,) * (p - 3 - r)] = r
    assert high == expected
    return expected


def spectrum(name, p, high):
    def content(t):
        return sum(j - i for i, w in enumerate(t) for j in range(w))

    edges.init(name, 6 * p, 251)
    out = []
    for t, m in sorted(
        edges.singlet(p).items(), key=lambda item: (sum(item[0]), item[0])
    ):
        s = 3 * p - sum(t)
        k = 6 * (p - s) + content((p - s,) * 3) + content((2,) * s) - content(t)
        assert k >= 0 and (k == 0) == (t in high) and m == 1
        c = edges.c.cochains(name, t)
        out.append(
            dict(
                t=t,
                dots=s,
                return_eigenvalue=k,
                source_cochains=c[-2][0],
                target_cochains=c[-1][0],
            )
        )
    if name == "G2":
        assert [
            sum(x["source_cochains"] for x in out if x["dots"] == s) for s in range(4)
        ] == [15, 48, 30, 3]
        assert [
            sum(x["target_cochains"] for x in out if x["dots"] == s) for s in range(4)
        ] == [9, 20, 11, 4]
    return out


def build(folder):
    exe = folder / "census"
    files = (
        "field slots prefix tail differential products rank generated census".split()
    )
    libs = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++17",
            "-O3",
            *(str(ENGINE / (x + ".cpp")) for x in files),
            *libs,
            "-o",
            str(exe),
        ],
        cwd=folder,
        check=True,
    )
    return exe


def compute(folder, exe, name, tags, prime):
    mode = "filtered" if prime == 251 else "dense"
    with TemporaryDirectory(dir=folder) as tmp:
        root = Path(tmp)
        subprocess.run(
            [
                sys.executable,
                "-B",
                str(HERE / "edges.py"),
                name,
                str(2 * max(map(sum, tags))),
                str(prime),
                "table",
                *[edges.code(t) for t in tags],
            ],
            check=True,
            cwd=root,
        )
        with (root / "check.log").open("w") as log:
            subprocess.run(
                [str(exe), "table", mode, "rows"], stdout=log, check=True, cwd=root
            )
        rows = defaultdict(dict)
        for line in (root / "rows").read_text().splitlines():
            entry = json.loads(line)
            t = tuple(entry["t"])
            y = entry["Y"]
            assert entry["sign"] == 1 and y not in rows[t]
            rows[t][y] = [entry[k] for k in ["C", "rank", "H", "stable", "generated"]]
        assert set(rows) == {s for t in tags for s in edges.c.shapes(t)}
        for t, line in rows.items():
            assert set(line) == set(range(sum(t) + 1))
            n = 0
            for y in range(sum(t) + 1):
                c, m, h, s, g = line[y]
                assert c == m + n + h and (
                    h >= g >= s >= 0 if t else (h, g, s) == (1, 0, 1)
                )
                n = m
            assert not n
        return rows


def inspect(folder, exe, name, p):
    high = targets(p)
    tags = list(high)
    if name == "G2":
        tags.extend([(3, 3, 1), (3, 2, 1, 1)])
    a, b = [compute(folder, exe, name, tags, prime) for prime in (251, 239)]
    assert a == b
    if name == "G2":
        gold = {
            tuple(row["t"]): row
            for row in json.load(gzip.open(ENGINE / "data/g2-25.json.gz"))
        }
        for t, line in a.items():
            for y, (c, m, h, s, g) in line.items():
                assert [c, m, h, s] == [
                    gold[t][k][y] for k in ("C", "ranks", "H", "stable")
                ]
        assert all(a[t][6][2:] == [1, 1, 1] for t in tags[-2:])
    rows = []
    for t, r in high.items():
        d = sum(t)
        assert d == 2 * p + r
        _, i, _, _, _ = a[t][d - 2]
        c, k, h, _, _ = a[t][d - 1]
        n, _, u, s, _ = a[t][d]
        assert not h and c == k + i and n == k + u and s == u
        rows.append(
            dict(
                t=t,
                shift=r,
                Y=d - 1,
                source=c,
                incoming=i,
                outgoing=k,
                source_classes=h,
                target=n,
                target_classes=u,
            )
        )
    assert sum(q["target_classes"] for q in rows) == (1 if p == 3 else 2)
    X = harmonic.norms(name, p)
    Y = exterior.verify(name, p)
    for key in ("group", "p", "cross", "coefficients", "harmonic"):
        assert X[key] == Y[key]
    print(name, rows, "harmonic", X["harmonic"], flush=True)
    return dict(
        group=name,
        p=p,
        checked_diagrams=len(a),
        checked_lengths=sum(map(len, a.values())),
        rank_digest=digest([[t, sorted(a[t].items())] for t in sorted(a)]),
        highest=rows,
        compact_singlets=spectrum(name, p, high),
        projected=X,
        exterior=Y,
    )


def main():
    with TemporaryDirectory() as name:
        folder = Path(name)
        exe = build(folder)
        data = [inspect(folder, exe, group, p) for group, p in (("G2", 3), ("F4", 5))]
    subprocess.run([sys.executable, "-B", str(HERE / "gram.py")], check=True)
    wick = json.loads((HERE / "gram.json").read_text())
    assert wick["target"]["det"] == data[0]["exterior"]["harmonic"]
    result = json.dumps(data, indent=2, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--write"]:
        (HERE / "results.json").write_text(result)
    else:
        assert not sys.argv[1:] and result == (HERE / "results.json").read_text()
    print("OK", sha256(result.encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
