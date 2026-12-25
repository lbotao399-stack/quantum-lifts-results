"""Paired first-coefficient tests on the polarized finite-identity ideals."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import sys, subprocess
from itertools import combinations

HERE = Path(__file__).resolve().parent
IDEAL = HERE.parent / "so9_sp4_marked_20261221/ideal"
sys.path.insert(0, str(IDEAL))
import replay as r


def sample(work, group):
    r.compile_in(work, [])
    src = (IDEAL / "probe.cpp").read_text()
    # Use eight tests in each direction. Recheck the two split equations
    # and closure before the pairing, exactly as for the smaller examples.
    for phrase, replacement in [
        ("false, 3", "false, 8"),
        ("true, 3", "true, 8"),
        ("assert(Factor(Mat(h)).r == 1);", "assert(h.m==8 && h.n==8);"),
    ]:
        assert src.count(phrase) == 1
        src = src.replace(phrase, replacement)
    (work / "test.cpp").write_text(src)
    r.command(
        work,
        r.CXX,
        "-std=c++20",
        "-O3",
        "-I",
        IDEAL,
        "-I",
        r.FRONT,
        "-I",
        work,
        "test.cpp",
        r.FRONT / "field.cpp",
        *r.LIB,
        "-o",
        "test",
    )
    with (work / "table").open("w") as f:
        r.command(
            work,
            sys.executable,
            "-B",
            IDEAL / "identities.py",
            group,
            "FECB:14",
            "FECB:15",
            "EDBBB:13",
            "EDBBB:14",
            "EDBBB:15",
            stdout=f,
        )
    print(group, "table", sha256((work / "table").read_bytes()).hexdigest(), flush=True)
    for p in (251, 239):
        with TemporaryDirectory(dir=work) as tmp:
            proc = r.command(
                tmp,
                work / "test",
                work / "table",
                str(p),
                "FECB",
                "EDBBB",
                stdout=subprocess.PIPE,
            )
        dims = []
        ranks = []
        rows = proc.stdout.splitlines()
        for line in rows:
            a = line.partition(" cpu ")[0].split()
            if not a:
                continue
            if a[0] == "space":
                dims.append((a[1], int(a[2]), int(a[3])))
            if a[0] == "projection":
                ranks.append((a[1], int(a[3])))
        if group == "C":
            assert dims == [
                ("FECB", 14, 92552),
                ("FECB", 15, 47256),
                ("EDBBB", 14, 7884),
                ("EDBBB", 13, 14647),
                ("EDBBB", 15, 1620),
            ]
            assert ranks == [("FECB", 37560), ("EDBBB", 6248)]
        else:
            ref = r.read("B")
            assert len(dims) == 5 and all(
                ref[t]["relations"][y] == n for t, y, n in dims
            )
            assert ranks == [
                ("FECB", ref["FECB"]["ideal_out"][14]),
                ("EDBBB", ref["EDBBB"]["ideal_out"][13]),
            ]
        a = rows[-1].partition(" cpu ")[0].split()
        assert a[:3] == ["sample", "FECB", "EDBBB"] and a[4] == "entries"
        entries = list(map(int, a[5:]))
        assert len(entries) == 64
        pairs = [
            (
                i,
                j,
                k,
                l,
                (
                    entries[i * 8 + k] * entries[j * 8 + l]
                    - entries[i * 8 + l] * entries[j * 8 + k]
                )
                % p,
            )
            for i, j in combinations(range(8), 2)
            for k, l in combinations(range(8), 2)
        ]
        rank = 2 if any(z[-1] for z in pairs) else int(any(entries))
        print(group, p, "dimensions", dims, "split ranks", ranks)
        print(" ".join(a))
        print(
            "rank",
            rank,
            "witness",
            next((q for q in pairs if q[-1]), None)
            if rank == 2
            else next(((j // 8, j % 8, z) for j, z in enumerate(entries) if z), None),
            flush=True,
        )
        assert rank == int(a[3])
        assert rank == (2 if group == "C" else 1)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (["B"], ["C"]):
        raise ValueError("specify B or C and enable assertions")
    r.manifest()
    print(sha256(Path(__file__).read_bytes()).hexdigest(), "marked.py")
    with TemporaryDirectory() as d:
        sample(Path(d), sys.argv[1])
