"""Replay on the full nonempty rows of the level-18 primitive quotient."""

from hashlib import sha256
from pathlib import Path
import sys


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    here = Path(__file__).resolve().parent
    manifest = (here / "inputs.sha256").read_bytes()
    for line in manifest.decode().splitlines():
        digest, name = line.split("  ", 1)
        if sha256((here / name).read_bytes()).hexdigest() != digest:
            raise RuntimeError(name)
    print(
        "Fixed files",
        len(manifest.splitlines()),
        sha256(manifest).hexdigest(),
        flush=True,
    )
    sys.path[1:1] = [str(here.parent), str(here.parent / "massey")]
    import dotted
    import undotted
    from classify import Projection, EXPECTED, projected
    from census import clear
    from ordered18 import matrices, spaces
    from partners18 import single_trace
    from short_pairs import gain
    from traces18 import echelon
    from twined import PHASES

    dotted.lower()
    undotted.lower()
    counts = [[0] * 9 for _ in range(2)]
    tested = set()
    for sign, i in [(-1, 0), (-1, 3), (-1, 1), (1, 1), (-1, 2)]:
        r = spaces(sign, PHASES[i], 7)
        m = matrices(r)
        for p in (0, 1):
            if (p, sign, i) not in EXPECTED:
                continue
            z = Projection(r, m, p)
            tested.add((p, sign, i))
            print("Row", p, "sign", sign, "phase", PHASES[i], z.result, flush=True)
            assert z.result == EXPECTED[p, sign, i]
            for j, n in enumerate(z.result):
                counts[p][j] += n * (6 if i == 3 else 1)
            if not p and i == 1:
                w = r[0][0]
                x = w.proj(single_trace(sign))
                assert gain(z.broad, [x]) == 1
                assert not gain(echelon(z.z + w.constraints(True)), [x])
                assert not gain(echelon(projected(r, m, 0, 1)), [x])
            if sign < 0 and not p and i != 2:
                undotted.check(i, r, m, z)
            if p and i in (0, 3):
                dotted.check(i, r, m, z)
            del z
        del r, m
        clear()
    assert tested == EXPECTED.keys()
    assert counts == [[85, 27, 9, 13, 11, 9, 9, 9, 9], [20, 8, 0, 0, 0, 0, 0, 0, 0]]
    print("Total", [x + y for x, y in zip(*counts, strict=True)])
    print(
        "Classical product reductions 35. First-order loss of a factor 26. Second-order loss 9."
    )
    print(
        "Completed mixed-order operations 16. Intersection on successive projections 10. Joint rank 41. With single-trace sums 43."
    )


if __name__ == "__main__":
    main()
