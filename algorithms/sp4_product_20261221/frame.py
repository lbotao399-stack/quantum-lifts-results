"""Explicit product frame and two integer minors on four diagonal planes."""

import json
import sys
from hashlib import sha256
from flint import fmpz_mat
from cartan import rows, Rows, idc, project, finite, iproj, cart, translated
from conventions import ROOT, W
from products import mul, specified_product


def recipe(marked, plain):
    def word(v):
        return "".join("+-XYZ"[idc.index(i)] for i in v)

    return {
        "marked": [[word(t), "".join("+-XYZ"[i] for i in u)] for t, u in marked],
        "plain": [word(t) for t in plain],
    }


def frames():
    frame = {}
    for s, n in [(0, 84), (2, 441)]:
        w = W[s]
        basis = Rows()
        vals = []
        for marked, plain, row in rows(w):
            if any(len(t) > 8 for v in row for t in v):
                continue
            if basis.add(finite(project(row, w))):
                vals.append(recipe(marked, plain))
                if len(vals) == n:
                    break
        assert len(vals) == n
        frame[str(s)] = vals
    return frame


def expand(r, w):
    def word(x):
        return bytes(idc["+-XYZ".index(i)] for i in x)

    z = {tuple(map(word, r["plain"])): 1}
    for t, u in reversed(r["marked"]):
        q = translated(word(t), tuple("+-XYZ".index(i) for i in u))
        z = mul({(v,): c for v, c in q}, z)
    assert z
    from slots import decode

    for v in z:
        legs = [decode(x) for t in v for x in t]
        assert len(legs) == sum(w) - 2
        assert w[:2] == tuple(sum(u[j] for u in legs) for j in range(2))
        assert w[2:] == tuple(sum(j in u[2] for u in legs) for j in range(3))
    assert all(len(t) in (2, 4, 6, 8) for v in z for t in v)
    return cart(iproj(z, w))


def verify(frame):
    assert list(frame) == ["0", "2"]
    for s, n in [(0, 84), (2, 441)]:
        block = frame[str(s)]
        assert len(block) == n
        columns = [expand(r, W[s]) for r in block]
        pivots = Rows()
        for col in columns:
            assert pivots.add(col)
        m = fmpz_mat([[u.get(k, 0) for u in columns] for k in pivots.rows])
        det = m.det()
        assert (
            det
            == {
                0: -(2**456) * 3**90 * 5**53 * 7**2,
                2: -(2**2395) * 3**93 * 5**6 * 7**2,
            }[s]
        )
        print("s", s, "size", n, "integer determinant", det, flush=True)
    assert not cart(specified_product())
    print("Cartan minor rank", 84 + 441)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    path = ROOT / "frame.json"
    if sys.argv[1:] == ["--record"]:
        table = frames()
        path.write_text(
            json.dumps(table, separators=(",", ":")).replace("},{", "},\n{") + "\n"
        )
    for p in [path, ROOT / "frame.py"]:
        print(sha256(p.read_bytes()).hexdigest(), p.name, flush=True)
    verify(json.loads(path.read_text()))
