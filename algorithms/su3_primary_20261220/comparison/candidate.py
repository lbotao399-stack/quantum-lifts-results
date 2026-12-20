"""Read the historical 47-product combination directly and expand all dotted replacements."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import factorial, prod, lcm
from pathlib import Path
import gzip
import json
import sys

ROOT = (
    Path(__file__).resolve().parents[3]
    / "nonperturbative-lift/contributions/dot-r007-t2-primary"
)
for filename, digest in {
    "su30_0.json.gz": "81f936300745c652c4279bb769365b59df01fdcb321860d657b7b6d3e1188ebc",
    "R007_recipe.json": "c82ec0745328b8482c12dec843bb25d25345f9f7dffa6776720a37971acba4df",
    "replay.py": "a6bc8ff37a271b0e49f04fba58622a146e88aa490558a875c12b66dadfa801de",
}.items():
    assert sha256((ROOT / filename).read_bytes()).hexdigest() == digest
sys.path.insert(0, str(ROOT))
import replay as m  # noqa: E402


def terms():
    archive = json.loads(gzip.decompress((ROOT / "su30_0.json.gz").read_bytes()))[
        "selected_recipes"
    ]
    formula = json.loads((ROOT / "R007_recipe.json").read_text())[
        "source_linear_combination"
    ]
    a = Counter()
    for i, c in formula:
        b = {(): Fraction(c)}
        for g in archive[i]:
            b = m.multiply(b, m.factor(tuple(g)))
        a.update(b)
    a = m.clean(a)
    assert len(a) == 348
    for x, y in [(0, 1), (1, 1), (0, 2), (1, 2)]:
        a = m.act(a, ("T", x, y))
    assert len(a) == 5080
    return a


def emit(a):
    signatures = Counter()
    groups = Counter()
    with open("literal", "w") as f:
        for w, r in a.items():
            letters = [i for t in w for i in t]
            lengths = "".join(str(len(t)) for t in w)
            assert len(letters) == 9
            steps = [p + q + len(t) for p, q, t in letters]
            y = "".join(str(k) for k in steps)
            signatures["".join(sorted(y))] += 1
            groups[tuple(sorted(letters))] += 1
            indices = sorted(range(9), key=lambda j: steps[j])
            k = sum(
                m.odd(t) * m.odd(u)
                for j, t in enumerate(letters)
                for i, u in enumerate(letters[:j])
                if steps[i] > steps[j]
            )
            x = ""
            d = 1
            previous = 0
            for j in indices:
                p, q, t = letters[j]
                h = len(t)
                n = p + q
                x += "3" * p + "4" * q + "".join(map(str, t))
                k += n * (n - 1) // 2 + n * (h + previous)
                previous += 1 + h
                d *= factorial(p) * factorial(q)
            k += sum(
                x[i] == "4" and x[j] == "3" for j in range(len(x)) for i in range(j)
            )
            assert sorted(x) == list("0000011223344")
            print(r * ((-1) ** k) / d, x, y, lengths, file=f)
    print(
        signatures,
        len(groups),
        sum(
            z * z * prod(map(factorial, Counter(g).values())) for g, z in groups.items()
        ),
    )
    print(lcm(*(x.denominator for x in a.values())))


if __name__ == "__main__":
    emit(terms())
