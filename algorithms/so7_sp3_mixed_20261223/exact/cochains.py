"""Recompute all the identities, first coefficients, preimages and marked symbols."""

from build import HERE, build, run, digest
from reduce import coefficients
from pathlib import Path
from tempfile import TemporaryDirectory
import os, sys, gzip

TAGS = ("FCCB", "EDCB")


def run_one(g, part):
    path = Path(g, part + ".log")
    print("start", g, part, flush=True)
    with path.open("w") as f:
        run("../exact", "../" + g + ".table", part, cwd=g, stdout=f)
    for l in path.read_text().splitlines():
        if l.split()[0] in (
            "route",
            "residual",
            "aug",
            "universal",
            "product",
            "derivation",
            "hook",
            "rational",
        ) and not l.startswith(("rational minor.", "rational rhs.")):
            print(l.partition(" cpu ")[0])
    if part == "weighted":
        assert [
            l.split()[-1]
            for l in path.read_text().splitlines()
            if l.startswith("route CBBB CBBBB")
        ] == ["18/35", "3/4"]
    print("done", g, part, flush=True)


def exported():
    yield "B/low-X"
    yield "B/low-labels"
    yield "C/source"
    yield "B/xt"
    yield "B/d"
    for t in TAGS:
        assert (
            Path("B", t + ".labels").read_bytes()
            == Path("C", t + ".labels").read_bytes()
        )
        yield "B/" + t + ".labels"
        yield "B/" + t + ".ker"
        for g in "BC":
            yield g + "/" + t + ".certificate"
            yield g + "/" + t + ".traces"
            yield g + "/" + t + ".first"
            yield g + "/" + ("weighted-" + t if g == "B" else t + ".incoming")


def dump():
    for name in exported():
        p = Path(name)
        print(digest(name), name)
        q = HERE / "data" / (name + ".gz")
        if q.exists():
            assert gzip.decompress(q.read_bytes()) == p.read_bytes()
    for g in "BC":
        for n in ("EBBBB-11.dat", "DCBBB-11.dat"):
            print(digest(Path(g, n)), g + "/" + n)


def calculate():
    build()
    for g in "CB":
        for task in (
            ["incidence", "symplectic"]
            if g == "C"
            else ["low", "weighted", "incidence", "synergy"]
        ):
            run_one(g, task)
        for t in TAGS:
            coefficients(g, t)
    dump()


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise ValueError
    if len(sys.argv) == 2:
        w = Path(sys.argv[1]).resolve()
        w.mkdir()
        os.chdir(w)
        calculate()
    else:
        with TemporaryDirectory() as tmp:
            os.chdir(tmp)
            calculate()
