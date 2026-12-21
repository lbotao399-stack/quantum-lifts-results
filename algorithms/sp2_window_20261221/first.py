"""Dense EEE and DDDB quotient ranks with a matrix-unit colour calculation."""

from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
import gzip, json, sys
import numpy as np
from flint import fmpz_mat, fmpq_mat
import run

HERE = run.HERE
ROOT = HERE.parent
S = ROOT / "su3_d1_20261221"
sys.path.insert(0, str(S))
import components


def bases():
    E = np.eye(25, dtype=np.int64).reshape(5, 5, 5, 5)
    yield "SO5", [E[i, j] - E[j, i] for i in range(5) for j in range(i)]
    E = np.eye(16, dtype=np.int64).reshape(4, 4, 4, 4)
    basis = [E[i, j] - E[j + 2, i + 2] for i in range(2) for j in range(2)]
    for a, b in ((0, 2), (2, 0)):
        for i in range(2):
            for j in range(i + 1):
                t = E[i + a, j + b]
                basis.append(t if i == j else t + E[j + a, i + b])
    yield "Sp2", basis


def colour():
    for g, B in bases():
        gram = fmpq_mat([[int(np.trace(x @ y)) for x in B] for y in B])
        inv = gram.inv()
        q = np.array([int(2 * x) for x in inv.entries()], dtype=np.int64).reshape(
            10, 10
        )
        assert fmpq_mat(q.tolist()) * gram == 2 * fmpq_mat(
            [[int(i == j) for j in range(10)] for i in range(10)]
        )
        D = []
        for t in B:
            m = q @ np.array([[np.trace(x @ (t @ y - y @ t)) for y in B] for x in B])
            assert not (m % 2).any()
            d = m // 2
            for k, z in enumerate(B):
                assert np.array_equal(
                    sum(d[i, k] * B[i] for i in range(10)), t @ z - z @ t
                )
            D.append(d)
        single = sum(
            q[i, j] * (x @ y) for i, x in enumerate(D) for j, y in enumerate(D)
        )
        c = int(single[0, 0])
        assert (
            np.array_equal(single, c * np.eye(10, dtype=np.int64))
            and c == dict(SO5=6, Sp2=12)[g]
        )
        K = sum(
            q[i, j] * np.kron(x, y) for i, x in enumerate(D) for j, y in enumerate(D)
        )
        I = np.eye(100, dtype=np.int64)
        T = I.reshape(10, 10, 100).transpose(1, 0, 2).reshape(100, 100)
        assert np.array_equal(K @ T, T @ K)
        ranks = {
            u: tuple(
                100
                - fmpz_mat(np.vstack([24 * K - u * c * I, T - e * I]).tolist()).rank()
                for e in (1, -1)
            )
            for u in (-24, -16, -12, -4, 0, 8)
        }
        assert ranks == {
            -24: (1, 0),
            -16: (5, 0),
            -12: (0, 10),
            -4: (14, 0),
            0: (0, 35),
            8: (35, 0),
        }
        print(g, "pair Casimir differences in adjoint twelfths", ranks)


def casimirs(work):
    sys.path.insert(0, str(work))
    import colour as b

    dist = {b.I: 0}
    for i in range(9):
        for u in list(dist):
            if dist[u] == i:
                for v, _ in b.step(u):
                    dist.setdefault(v, i + 1)
    nodes = sorted(dist, key=lambda x: (dist[x], x))
    assert len(nodes) == 55
    v = [(x + y) * (x + y + 4) + y * (y + 2) for x, y in nodes]
    (work / "cas").write_text(" ".join(map(str, v)) + "\n")


def check(work):
    for f in [
        HERE / "first.py",
        HERE / "first.cpp",
        HERE / "data/sp2-31.json.gz",
        S / "fan.hpp",
        S / "components.py",
        ROOT / "g2_d2_20261219/checks/components.py",
    ]:
        print(sha256(f.read_bytes()).hexdigest(), f.relative_to(ROOT))
    components.components()
    colour()
    run.stage(work)
    casimirs(work)
    s = (S / "fan.hpp").read_text()
    for src, dst in (
        ("cas[2] == 9 && cas[3] == 9", "cas[1] == 12"),
        ("cas[a] - 9", "cas[a] - 12"),
        ("cas[a] - 18", "cas[a] - 24"),
    ):
        assert s.count(src) == 1
        s = s.replace(src, dst)
    (work / "fan.hpp").write_text(s)
    v = next(
        x
        for x in json.load(gzip.open(work / "data/sp2-31.json.gz"))
        if x["t"] == [5, 5, 5]
    )
    (work / "selected").write_bytes(
        bytes(n % 256 for w, r in v["routes"]["1,10"]["complement"] for n in r)
    )
    run.call(
        work,
        run.CXX,
        "-std=c++17",
        "-O3",
        "-Wall",
        "-I",
        work,
        "-I",
        run.F,
        HERE / "first.cpp",
        "prefix.cpp",
        "rank.cpp",
        *[f for f in run.LINK if f.name != "slots.cpp"],
        *run.LIB,
        "-o",
        "first",
    )
    for p in ("251", "239"):
        tab = work / ("s" + p)
        run.call(work, *run.PY, "tables.py", "Sp2", "36", p, "0", tab)
        print(p, sha256(tab.read_bytes()).hexdigest())
        with TemporaryDirectory(dir=work) as tmp:
            run.call(
                tmp,
                work / "first",
                tab,
                work / "cas",
                *([work / "selected"] if p == "251" else []),
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as temp:
        check(Path(temp).resolve())
