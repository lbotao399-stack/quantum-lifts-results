"""Compute full last-step relations at the two new nine-letter endpoints."""

from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from level35.relations import verify
from window import code, shape

CASES = {"CCCBBAA": (53, 144), "DCBBBAA": (188, 493)}


def lower(path):
    ends = list(map(shape, CASES))
    with (path / "lower").open("w") as f:
        for line in (path / "routes").read_text().splitlines():
            r = json.loads(line)
            t = tuple(r["t"])
            if any(
                len(t) <= len(u) and all(i <= j for i, j in zip(t, u)) for u in ends
            ):
                print(code(t), r["Y"], r["cartan"], file=f)


if __name__ == "__main__":
    previous = HERE.parent / "level35/data/su3-35.json.gz"
    verify(sys.argv[1], previous, CASES[sys.argv[1]])
