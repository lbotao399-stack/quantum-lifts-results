"""Replay simultaneous products, with and without the total translations."""

from pathlib import Path
from tempfile import TemporaryDirectory
import gzip
import os
import hashlib
import sys
import json

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "so9_sp4_window_20261221"
sys.path.insert(0, str(OLD))
import probes  # noqa: E402

nine = probes.nine
expected = {
    "GCCB": (71, 18, 1, 1),
    "GCBBA": (84, 26, 3, 4),
    "HBBBA": (51, 17, 2, 4),
    "FDBBA": (77, 32, 2, 2),
    "FCCBA": (44, 11, 1, 1),
    "HCBB": (87, 34, 1, 2),
    "IBBB": (38, 17, 0, 1),
}


def verify(p):
    for f, tag in [("local", "rules"), ("loop", "loop"), ("insert", "in")]:
        nine.py(f + ".py", p, log=tag + p)
    tab = {
        nine.label(row["t"]): row
        for row in json.load(gzip.open(probes.SO / "data/so9.json.gz"))
    }
    seq = [
        k
        for k, row in tab.items()
        if sum(row["t"]) in (10, 12, 14, 15)
        and row["t"][0] <= 9
        and 2 * sum(row["t"]) + sum(row["t"][3:]) <= 33
    ]
    nine.call(["./base", "rules" + p, "b" + p, *seq], log="base" + p, VERIFY="1")
    nine.call(["./probes", "rules" + p, "b" + p], log="test" + p)
    saw = {}
    for line in Path("test" + p).read_text().splitlines():
        print(p, line.rstrip())
        tag, s, *v = line.split()
        if tag == "terminal":
            if s == "FBBBB":
                assert line.rstrip().endswith("DBBB 1") or line.rstrip().endswith(
                    "DBBB 1 BBBBB 1"
                )
            continue
        assert tag == "pair"
        saw[s] = tuple(map(int, v))
        x = tab[s]
        assert saw[s][1] == x["ideal_H"][14] == x["stable"][14] - x["stable_image"][14]
    assert saw == expected


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        os.chdir(d)
        nine.ENV["PYTHONPATH"] = d
        source = (OLD / "probes.cpp").read_text()
        assert source.count("void test(") == 1
        Path("lower.hpp").write_text(source.split("void test(")[0])
        for f in [Path("lower.hpp"), OLD / "probes.py", Path(__file__)]:
            print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
        probes.ROOT = ROOT
        probes.inputs()
        for p in ["251", "239"]:
            verify(p)
        print("passed", nine.usage())
