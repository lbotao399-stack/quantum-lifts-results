"""All remaining last operations on lower first-page survivors at IGG."""

from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from igg import HERE, PY, build, pcode, run, source


def symmetrizer():
    # Add row-one boxes of contents 7,8 and a row-three box of content 4.
    orders = ((7, 8, 4), (7, 4, 8), (4, 7, 8))
    weights = []
    for start in orders:
        avg = dict.fromkeys(orders, Fraction(0))
        for word in ((), (0,), (1,), (0, 1), (1, 0), (0, 1, 0)):
            state = {start: Fraction(1)}
            for i in word:
                step = dict.fromkeys(orders, Fraction(0))
                for order, value in state.items():
                    diff = order[i + 1] - order[i]
                    step[order] += value / diff
                    if abs(diff) > 1:
                        swap = list(order)
                        swap[i], swap[i + 1] = swap[i + 1], swap[i]
                        step[tuple(swap)] += value * (1 - Fraction(1, diff))
                state = step
            for order, value in state.items():
                avg[order] += value / 6
        weights.append(avg[start])
    assert weights == [Fraction(1, 6), Fraction(5, 18), Fraction(5, 9)]
    assert sum(weights[:2]) == Fraction(4, 9)
    print("symmetrizer", *weights, "HGF", sum(weights[:2]))


def check(d):
    symmetrizer()
    source(d)
    build(d, ("kernel",))
    (d / "frames").mkdir()
    for name, b, y, incoming, outgoing, copies in (
        ("HGE", 1, 11, 4068, 17014, 3),
        ("IGD", 1, 11, 1573, 9110, 2),
        ("HGF", 0, 12, 15244, 42219, 3),
        ("IGE", 0, 12, 12831, 45751, 10),
        ("IGF", 0, 14, 115860, 187898, 1),
    ):
        sizes = d / (name + ".keys")
        run(
            d,
            [
                *PY,
                HERE / "dimensions.py",
                "table",
                name,
                str(b),
                "5",
                str(y + 1),
                sizes,
            ],
            name + ".layout",
        )
        log = run(
            d,
            ["./kernel", "table", name],
            name + ".log",
            SIGN_ONLY=b,
            LAST_Y=y,
            SIZES=sizes,
            SU_RUNS=d / "frames",
            THRESH=520,
            FRAME_MIB=105,
            STREAM=11800,
            KEEP=385,
            CHUNK=1984,
            SLAB=290,
        )
        ranks = pcode(log)
        assert ranks[y - 1][0] == incoming and ranks[y] == (outgoing, copies)
        print(name, b, y, incoming + outgoing + copies, incoming, outgoing, copies)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        check(Path(tmp).resolve())
