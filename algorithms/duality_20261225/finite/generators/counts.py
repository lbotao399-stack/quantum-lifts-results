"""The indecomposables in the first scalar module. Degrees are free scalar counts."""

from collections import Counter
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(BASE))
from groups import KLEIN, tag, GROUPS  # noqa: E402


def degrees(group):
    s, n = group
    if s == "C":
        if n == 1:
            return [2] * 10
        if n == 2:
            return [2] * 4 + [4] * 6
        a = [2, 2, 4, 4, 4]
        if n % 2 == 0:
            return a + [n] * 4
        return a + [n - 1] * 2 + [n + 1] * 4 + [2 * n] * 2
    if s == "D":
        if n == 2:
            return [2] + [4] * 6
        if n % 2 == 0:
            return [4, 4, n, n, n + 2]
        return [4, 4, n - 1, n + 1, n + 1, 2 * n]
    if s[0] == "2":
        a, b, h = (4, 2 * n, 2 * n + 2) if s == "2D" else KLEIN[s[-1]]
        return [2, 4, a, b, h, a, b, h, a + 2, b + 2]
    return {"T": [2, 4, 4, 6, 6], "O": [4, 6, 8], "I": [6, 10, 14]}[s]


def result(group):
    return Counter(degrees(group))


if __name__ == "__main__":
    print("group,total,level x multiplicity")
    for g in GROUPS:
        r = result(g)
        print(
            tag(g),
            sum(r.values()),
            " ".join(f"{26 + 2 * d}x{v}" for d, v in sorted(r.items())),
            sep=",",
        )
