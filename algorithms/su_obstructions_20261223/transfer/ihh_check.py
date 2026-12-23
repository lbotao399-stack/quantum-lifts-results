"""Directly span the denominator at 239 without any lowering calculation."""

import argparse
import shutil
import sys
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory

from ihf import HERE, action, build, pcode, run, sha, shape, tables

if not __debug__:
    raise RuntimeError("enable assertions")


def table(d):
    old = tables.setup

    def restrict(*args):
        old(*args)
        rows = sorted(tables.c.shapes(shape("IHH")), key=lambda t: (sum(t), t))
        tables.c.diagrams = lambda _: rows

    tables.setup = restrict
    try:
        with redirect_stdout(sys.stderr):
            tables.build("SU3", 50, 239, 1, d / "table")
    finally:
        tables.setup = old
    assert (
        sha(d / "table")
        == "8aaf48cb4780bb3827166514b2e928da46f955e976d719350be90c507686e3e1"
    )
    print("table", sha(d / "table"))
    (d / "frames").mkdir()


def check(d):
    table(d)
    build(d, ("kernel", "words"))
    sizes = set()
    for tag, y, i, j, h in (
        ("HHG", 12, 5168, 21732, 1),
        ("IHG", 14, 106718, 243864, 6),
    ):
        opts = action(d, tag, 0)
        sizes.update(opts["SIZES"].read_text().splitlines())
        log = run(
            d, ["./kernel", "table", tag], tag + ".cycles", LAST_Y=y, AUGMENT=y, **opts
        )
        assert (
            f"total {i} + rank {j} + free {h} = {i + j + h} + 0" in log
            and "verified on all" in log
        )
        f = d / (tag + ".seed")
        (d / "solution.bin").rename(f)
        assert (
            sha(f)
            == {
                "HHG": "2447f1328b788b3b01c052e729dd91ecae0898c3e4d58ba592f866e7a9e0b76d",
                "IHG": "a2954c38caf0ca1e43dc73424aa9629d1aeb4bc2afd93bece39a164b82c65e23",
            }[tag]
        )
        print(tag, y, i, j, h, sha(f))
    opts = action(d, "IHH", 0)
    sizes.update(opts["SIZES"].read_text().splitlines())
    opts["SIZES"] = d / "keys"
    opts["SIZES"].write_text("".join(s + "\n" for s in sorted(sizes)))
    cmd = ["./kernel", "table", "IHH"]
    r = pcode(run(d, cmd, "IHH.split", LAST_Y=14, **opts))
    assert [r[y] for y in range(12, 15)] == [(12509, 0), (52191, 0), (138714, 8)]
    print("IHH", r[13], r[14])
    shutil.copyfile(HERE / "words/IHHcheck.txt", d / "plan")
    assert (
        sha(d / "plan")
        == "fe90b948d4a5854621e8fb047a6efffa7679cebf53f7f5b28f67eff6bc411123"
    )
    v = run(d, ["./words", "0"], "mix.log", **opts)
    assert "closed IHH 392808 x 7" in v
    assert (
        sha(d / "marked.bin")
        == "3d5cda6e79bc986c7c18e607c93cbdf6fe163111611759434ddf6f1305db8335"
    )
    print("seven cycles", sha(d / "marked.bin"), "closed on", 392808)
    pivot = d / "piv.IHH.0.13"
    pivot.rename(d / "plain.13")
    try:
        log = run(
            d,
            cmd,
            "minor.log",
            LAST_Y=13,
            AUGMENT=13,
            COLUMNS=7,
            EXTRA="marked.bin",
            **opts,
        )
    finally:
        (d / "plain.13").rename(pivot)
    line = "total 12509 + rank 52198 + free 0 = 64700 + 7"
    assert line in log and "verified on all 190913 rows" in log, log[-750:]
    print(line, "independent", 7)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    a = p.parse_args()
    if a.work:
        a.work.mkdir()
        check(a.work.resolve())
    else:
        with TemporaryDirectory() as tmp:
            check(Path(tmp).resolve())
