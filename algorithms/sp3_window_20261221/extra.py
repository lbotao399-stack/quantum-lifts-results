"""Full four-path split and commuting-symbol minors for the last two shapes."""

from prepare import ROOT
from dimensions import REGION, code, read
from pathlib import Path
import sys, os, subprocess, importlib.util
from collections import Counter
from aggregate import weights

FOUR = ROOT.parent / "sp4_product_20261221"
sys.path[:0] = [str(FOUR), str(ROOT.parent / "sp_product_family_20261221")]
import skew


def test(ideal):
    # Increase only the number of split functionals. Leave both evaluations unchanged.
    raw = (FOUR / "tape.cpp").read_text()
    assert raw.count("440") == 3 and raw.count("700") == 1
    Path("wide.cpp").write_text(raw.replace("700", "940").replace("440", "680"))
    pkg = (FOUR / "ranks.py").read_text()
    assert pkg.count(":440]") == 1
    Path("wide.py").write_text(pkg.replace(":440]", ":680]"))
    spec = importlib.util.spec_from_file_location("wide", Path("wide.py"))
    ranks = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ranks)
    subprocess.run(
        [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "wide.cpp", "-o", "tape"],
        check=True,
    )
    for w, targets in [
        ((2, 0, 6, 4, 0), ["GE", "GDA", "FEA", "FDAA"]),
        ((0, 0, 6, 3, 3), ["FCC"]),
    ]:
        parts = Counter()
        for t in REGION:
            if sum(t) != sum(w):
                continue
            n = sum(n * weights(t).get(q, 0) for q, n in ranks.weyl(w).items())
            assert n >= 0
            if n:
                parts[code(t)] = n
        assert parts == Counter(targets)
        row = {}
        out = 0
        for y in range(8, 13):
            h = sum(n * ideal[read(u), y] for u, n in parts.items())
            N = skew.dimension("C", 3, y - 6, w[2:] + w[:2])
            out = N - h - out
            assert out >= 0
            row[0, y] = (N, out, out + h if h else 0)
        print("compact", w, targets, row[0, 10])
        assert out == 0
        ranks.images(Path.cwd(), 0, 10, 131, rank=3, weights=(w,), table=row)
