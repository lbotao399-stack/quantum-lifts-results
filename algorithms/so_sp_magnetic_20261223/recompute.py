"""Reconstruct the changing ideal complexes from their diagram labels alone."""

import csv
import hashlib
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path
from flint import nmod_mat
from blocks import ALG, HERE, changes, code, dims

SRC = ALG / "so9_sp4_marked_20261221/ideal"
THIRD = ALG / "sp3_window_20261221/level30/third.patch"
sys.path.insert(0, str(SRC))
import replay as colour  # noqa: E402

FIELDS = "group rank dots diagram length dimension split symbol_increment sha256_251 sha256_239".split()
DATA = HERE / "minors.csv"


def compile_profiles(work):
    for f in [*sorted(SRC.glob("*.cpp")), SRC / "identities.py", HERE / "profiles.cpp"]:
        (work / f.name).write_bytes(f.read_bytes())
    for f in (THIRD, HERE / "four.patch"):
        colour.command(work, "patch", "-s", "-p0", "-i", f)
    # Only SPLIT is requested. The loop value in interact is never evaluated.
    colour.HERE = work
    colour.compile_in(work, ["profiles"])


def matrix(f, m, n):
    b = f.read_bytes()
    assert len(b) == m * n
    return list(memoryview(b).cast("b"))


def verify_group(run, g, r, s, seq, p):
    with TemporaryDirectory(dir=run) as sub:
        d = Path(sub)
        terms = list(map(code, seq))
        with (d / "input").open("w") as f:
            colour.command(
                d, sys.executable, "-B", HERE / "prefix.py", str(r), g, *terms, stdout=f
            )
        result = colour.command(
            d,
            run / "profiles",
            "input",
            str(p),
            str(2 * r + 2),
            *terms,
            stdout=subprocess.PIPE,
        )
        images = {}
        symbols = {}
        for line in result.stdout.splitlines():
            row = line.partition(" cpu ")[0].split()
            if row[0] not in ("symbol", "image"):
                continue
            key = (row[1], int(row[2]))
            bucket = images if row[0] == "image" else symbols
            assert key not in bucket
            bucket[key] = tuple(map(int, row[3:]))
        records = {}
        for t in seq:
            k = code(t)
            prev = None
            b = dims(g, r, s, t)
            first = max(2 * r + 2, sum(t) - 3)
            if g == "C" and r == 5 and k == "IEB":
                first = 12
            for y in range(first, sum(t) + 1):
                n, m, rank = images.pop((k, y))
                i = y - 2 * r - 2
                assert n == b[i] and m == (b[i + 1] if i + 1 < len(b) else 0)
                name = f"{k}-{y}"
                raw = matrix(d / (name + ".split"), m, n)
                a = nmod_mat(m, n, raw, p)
                assert a.rank() == rank
                if prev is not None:
                    assert not (a * prev).rank()
                z = []
                value = ""
                if not y % 2 and sum(t) - y <= 3:
                    N, inc, actual, h, extra, defect, height = symbols.pop((k, y))
                    assert (
                        N == n
                        and actual == rank
                        and inc == (0 if prev is None else prev.rank())
                    )
                    assert h == n - inc - rank and extra == h and defect == 0
                    z = matrix(d / (name + ".rows"), height, n)
                    stacked = nmod_mat(m + height, n, raw + z, p)
                    assert stacked.rank() + inc == n
                    if prev is not None:
                        assert not (stacked * prev).rank()
                    value = extra
                sha = hashlib.sha256(bytes(q % 256 for q in raw + z)).hexdigest()
                records[(g, r, s, k, y)] = (n, rank, value, sha)
                prev = a
        assert not images and not symbols
        return records


def run(write=False):
    out = []
    with TemporaryDirectory() as wd:
        w = Path(wd)
        compile_profiles(w)
        for g in "BC":
            colour.command(w, sys.executable, "-B", HERE / "prefix.py", "4", g, "test")
        for (g, r, s), seq in sorted(changes().items()):
            a, b = [verify_group(w, g, r, s, seq, p) for p in (251, 239)]
            assert a.keys() == b.keys()
            for key, val in sorted(a.items()):
                assert val[:3] == b[key][:3]
                out.append([*key, *val, b[key][3]])
            print(g, r, s, len(seq), len(a), "two frames and FLINT", flush=True)
    if write:
        with DATA.open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerows([FIELDS, *out])
    with DATA.open(newline="") as f:
        assert list(csv.reader(f)) == [FIELDS, *[list(map(str, v)) for v in out]]
    print("verified", len(out), "slices", hashlib.sha256(DATA.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise ValueError("enable assertions and use --write only for a new table")
    run(bool(sys.argv[1:]))
