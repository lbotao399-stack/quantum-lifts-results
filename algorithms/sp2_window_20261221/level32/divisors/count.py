"""Count common simple directions, poles and zeros at rank two."""

from pathlib import Path
from collections import Counter
import sys, csv

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(HERE.parent))
from pages import strip, shape

if not __debug__:
    raise RuntimeError("enable assertions")
disjoint, common = Counter(), Counter()
for row in Path(sys.argv[1]).read_text().splitlines():
    s, y, rank, n, b = row.split()
    for q, w in strip.weights(shape(s)).items():
        j = 2 * sum(q) + sum(q[3:])
        if j <= 32:
            disjoint[j] += w * int(b)
            common[j] += w * (int(n) - int(b))
assert +common == Counter({32: 36})
assert sum(disjoint.values()) == 35637
unit = 0
for v in csv.DictReader((HERE / "data/levels.csv").open()):
    j = int(v["j"])
    assert int(v["simple"]) == disjoint[j] + common[j]
    unit += int(v["Laurent_image"]) - 2 * disjoint[j]
    if disjoint[j]:
        print("level", j, "disjoint", disjoint[j], "common", common[j])
assert unit == 25400809
print("poles", sum(disjoint.values()), "units", unit, "zeros", sum(disjoint.values()))
