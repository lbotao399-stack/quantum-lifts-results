"""Prepare the independent three-colour product and stable-relation checks."""

import json
from pathlib import Path


def label(t):
    return "".join(chr(64 + x) for x in t)


def prepare(directory, parents):
    top = (4, 3, 3, 2, 2)
    with (directory / "parents").open("w") as out:
        for line in parents.read_text().splitlines():
            r = json.loads(line)
            v = tuple(r["t"])
            d = sum(top) - sum(v)
            y = r["Y"]
            if (
                d not in (1, 2, 3)
                or y + (0 if d == 1 else d) != 9
                or not r["H"]
                or r["sign"] != (-1) ** y
            ):
                continue
            if len(v) > 5 or not all(
                z <= x <= w for x, w, z in zip(v + (0,) * len(top), top, top[1:] + (0,))
            ):
                continue
            print(label(v), y, r["stable"], r["H"], file=out)


def lower(directory: Path):
    top = (4, 3, 3, 2, 2)
    with (directory / "lower").open("w") as out:
        for line in (directory / "routes").read_text().splitlines():
            r = json.loads(line)
            v = tuple(r["t"])
            if len(v) <= 5 and all(x <= w for x, w in zip(v, top)):
                print(label(v), r["Y"], r["cartan"], file=out)
