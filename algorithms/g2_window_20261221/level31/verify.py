"""Audit the two fields and the new first images, or rebuild every entry."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import gzip
import json
import shutil
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE.parent))
import run as prior


def replace(file, old, new):
    text = file.read_text()
    assert text.count(old) == 1
    file.write_text(text.replace(old, new))


def stage(d):
    prior.prepare(d)
    for name in ("run.py", "pages.py"):
        shutil.copyfile(HERE.parent / name, d / name)
    shutil.copyfile(d / "data/pages.csv.gz", d / "data/pages_old.csv.gz")
    shutil.copytree(DATA, d / "data", dirs_exist_ok=True)
    prior.call(d, ["patch", "-s", "-p0", "-i", HERE / "pages.patch"])
    replace(
        d / "audit.py",
        "cap == 30 and len(rows) == 424",
        "cap == 31 and len(rows) == 466",
    )
    replace(d / "census.cpp", "j > 30", "j > 31")


def compile_engine(d):
    root = HERE.parent.parent
    for f in ["rank.cpp", "rank.hpp", "census.hpp", "generated.cpp"]:
        shutil.copyfile(prior.BASE / f, d / f)
    for source, stop in [
        ("sp2_window_20261221/frames.patch", "results.py"),
        ("sp2_window_20261221/level32/stripes.patch", "native_counts.py"),
    ]:
        s = (root / source).read_text()
        (d / "step.patch").write_text(
            s[s.index("--- rank.cpp") : s.index("--- " + stop)]
        )
        prior.call(d, ["patch", "-s", "-p0", "-i", "step.patch"])
    files = [d / (x + ".cpp") for x in ("census", "prefix", "rank", "generated")]
    files += [
        prior.BASE / (x + ".cpp")
        for x in ("field", "tail", "differential", "products", "slots")
    ]
    prior.call(
        d,
        [
            prior.CXX,
            "-O3",
            "-std=c++17",
            "-I",
            d,
            "-I",
            prior.BASE,
            *files,
            *prior.LIB,
            "-o",
            "census",
        ],
    )
    for f in files:
        print(sha256(f.read_bytes()).hexdigest(), f.name)


def raw(d, p, chosen):
    table = d / str(p)
    prior.call(d, [*prior.PY, prior.BASE / "tables.py", "G2", 36, p, 0, table])
    print("table", p, sha256(table.read_bytes()).hexdigest())
    with TemporaryDirectory(dir=d) as child:
        wd = Path(child)
        prior.call(wd, [d / "census", table, "filtered", "rows", *chosen], "log")
        return sorted(
            [json.loads(r) for r in (wd / "rows").read_bytes().splitlines()],
            key=lambda r: (sum(r["t"]), r["t"], r["Y"]),
        )


def audit(d, mode):
    import results, manifest, audit

    old = json.load(gzip.open(d / "data/g2-30.json.gz"))
    rows = json.load(gzip.open(d / "data/g2-31.json.gz"))
    assert len(old) == 424 and len(rows) == 466
    oldtab = {tuple(v["t"]): v for v in old}
    tab = {tuple(v["t"]): v for v in rows}
    assert all(tab[t] == v for t, v in oldtab.items())
    assert [
        v
        for v in gzip.open(d / "data/g2-31.csv.gz")
        if v.startswith(b"j,") or int(v.split(b",", 1)[0]) <= 30
    ] == list(gzip.open(d / "data/g2-30.csv.gz"))
    alt = json.load(gzip.open(DATA / "routes-239.json.gz"))
    assert len(alt) == 633

    def unpack(v):
        for y, h in enumerate(v["H"]):
            hook = y in (2, 6) and v["t"] == [y] + [1] * (sum(v["t"]) - y)
            yield dict(
                t=v["t"],
                sign=1,
                Y=y,
                C=v["C"][y],
                rank=v["ranks"][y],
                H=h,
                stable=v["stable"][y],
                generated=v["products"][y] + int(hook),
                **v["routes"].get(f"1,{y}", {}),
            )

    if mode != "audit":
        compile_engine(d)
    for p in (251, 239):
        source = [
            r for v in rows if p == 251 or tuple(v["t"]) in oldtab for r in unpack(v)
        ]
        if p == 239:
            source.extend(alt)
        source.sort(key=lambda r: (sum(r["t"]), r["t"], r["Y"]))
        checked = results.diagrams(source, "G2", 31, False, p == 239)
        if p == 251:
            assert checked == tab
        for t, v in checked.items():
            assert all(
                v[k] == tab[t][k] for k in ("H", "C", "stable", "ranks", "products")
            )
        if mode != "audit":
            chosen = (
                []
                if mode == "full"
                else (
                    ["ECCBA", "DBBBBA", "ECCAAA", "DBBBAAA"]
                    if mode == "decisive"
                    else ["DBBBBA"]
                )
            )
            rebuilt = raw(d, p, chosen)

            def extract(v):
                return {
                    k: a
                    for k, a in v.items()
                    if p == 251 or k not in ("complement", "dual")
                }

            part = [
                r
                for r in source
                if not chosen
                or any(
                    prior.contains(tuple(ord(x) - 64 for x in s), r["t"])
                    for s in chosen
                )
            ]
            assert list(map(extract, rebuilt)) == list(map(extract, part))
            print("matched rebuilt lengths", p, len(part))
    results.compare(tab, checked, "G2", False, 31)
    manifest.save("G2", 31, rows, False)
    audit.complete("G2", 31)
    prior.call(d, [*prior.PY, "pages.py"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    mode, *other = sys.argv[1:] or ["audit"]
    assert not other and mode in ("audit", "smoke", "decisive", "full")
    for f in [Path(__file__), HERE / "pages.patch", *sorted(DATA.glob("*"))]:
        print(sha256(f.read_bytes()).hexdigest(), f.name)
    with TemporaryDirectory(suffix=".nosync") as work:
        d = Path(work).resolve()
        stage(d)
        audit(d, mode)
    print(mode, "passed")
