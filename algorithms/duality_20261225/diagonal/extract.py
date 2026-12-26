"""Optional readback of primitive.txt from the pinned diagram calculation."""

import sys
from pathlib import Path
from fractions import Fraction
from hashlib import sha1
from components import normal, read, threshold


def check_source(tower):
    for path, expected in (
        (tower / "primitive.tsv", "32f9a1225233db0c6deaaa0a23e80138cc8c2b93"),
        (tower / "dressing.py", "d758f1d62d2f583b8cb6046a413f3e0e0f4de107"),
        (tower / "band.py", "43ccbd47b01c4ca15f39d993f6f173a06c05cc0e"),
        (tower.parent / "n4su2.py", "578bed762c0857f727469c7231c90d1c466fad4e"),
        (tower / "operators.py", "f2e07e30b5707408b39ea9d0af4a802cc07b6e9b"),
        (tower / "descendants.py", "6c2c51c90cf8d8f88936aadd69469ea323b243f6"),
    ):
        data = path.read_bytes()
        assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == expected


def run(dressing):
    N = dressing.N

    def convert(p):
        out = {}
        for w, c in p.items():
            k, s = normal(
                tuple(
                    N.LJ[t] + 8 * N.LP[t] + 32 * N.LQ[t] + 64 * (1, 0, 2)[N.LC[t]]
                    for t in w
                )
            )
            assert s and k not in out
            out[k] = s * c
        return out

    assert convert(dressing.base) == threshold()
    for j, z in enumerate(dressing.coefficients()):
        pure = convert({w: c for w, c in z.items() if all(N.LC[t] == 1 for t in w)})
        print("Binomial column, Cartan terms", j, len(pure))
        if j:
            assert not pure
            continue
        out = {}
        for w, c in pure.items():
            assert len(w) <= 12
            u = tuple(sorted(w + (7,) * (12 - len(w))))
            assert u not in out
            out[u] = Fraction(4 * c, dressing.DEN)
        assert out == read("primitive.txt")
    assert j == 4


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit(
            "Use python3 -B extract.py /path/to/holomorphic-topological-feynman-diagrams"
        )
    tower = Path(sys.argv[1]).resolve() / "subject/physics/bps/tower"
    check_source(tower)
    sys.path.insert(0, str(tower))
    import dressing

    run(dressing)
