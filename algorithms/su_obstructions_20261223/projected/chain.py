"""Four-colour singlet. Reconstruct the source and the separate ordered actions."""

import argparse
import struct
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from hidden import digest, dimensions, setup
from ward import HERE, PY, build, run

if not __debug__:
    raise RuntimeError("enable assertions")


def prepare(d):
    setup(d, ["project.cpp", "direct.hpp", "flow.hpp"])
    build(d, ("kernel", "project"))
    run(d, [*PY, HERE.parent / "transfer/casimir.py", d, "4"])
    assert (
        digest(d / "casimir")
        == "3232e2ba629bebf39c457af8b3e38f5f08071766985b428350551a2769002f3f"
    )


def options(d, tag, end):
    return dict(
        SIZES=dimensions(d, tag, end),
        SU_RUNS=d / "frames",
        THRESH=525,
        FRAME_MIB=120,
        STREAM=10600,
        CHUNK=1696,
        KEEP=420,
        SLAB=320,
        SIGN_ONLY=0,
    )


def source(d):
    log = run(
        d,
        ["./kernel", "table", "FFF"],
        "FFF.log",
        **options(d, "FFF", 14),
        LAST_Y=13,
        AUGMENT=13,
    )
    assert "component 11 29105 0 " in log and "component 12 51550 15 " in log
    assert "total 51550 + rank 57877 + free 1 = 109428 + 0" in log
    assert "verified on all 97902 rows" in log
    (d / "solution.bin").rename(d / "FFF.seed")
    assert (
        digest(d / "FFF.seed")
        == "9e91a8dc7409d6501dcb2b5d502c471851ad627f3021272c8dcaa1ae8ab0a341"
    )
    raw = (d / "FFF.seed").read_bytes()
    assert len(raw) == 4 + 109428 and struct.unpack("i", raw[:4]) == (1,)
    assert any(raw[4:]) and not any(raw[4 + 52694 :])
    print("FFF", 109428, 51550, 57877, 1, "verified", 97902)


def column(d, name, length, count, sha):
    file = d / (name + ".bin")
    col = np.fromfile(file, dtype=np.int8).astype(np.int16)
    assert len(col) == length and int(np.count_nonzero(col)) == count
    assert np.max(np.abs(col)) <= 125
    print(name, length, count, flush=True)
    assert digest(file) == sha
    return col


def verify_raw(d):
    first = column(
        d,
        "first",
        585337,
        343600,
        "ec0c80ab7f3846b867e0b8d842033f52fc23a21670132751c7d1c357432c936e",
    )
    assert not np.any(first[344991:])
    column(
        d,
        "direct",
        622050,
        13931,
        "6eab184d8fdfd6556908ab94b7acfc03cd046e48509e53f6e0be165f3d6a519a",
    )
    out = column(
        d,
        "out",
        315451,
        101809,
        "91ae18bcb75a3e9ed9d90fb55851235c57194699791aec6fa3e2b10b45f83773",
    )
    square = column(
        d,
        "square",
        315451,
        101809,
        "c9409811ec356ecc3a1d1d0c9764ac7afcf7e4f442ea81d1314f599b5fcc868d",
    )
    assert not np.any(out + square)
    assert not np.any(out[233006:])
    print("Q0 Q2 + Q1 Q1 on source, all", len(out), "rows zero")


def action(d, name):
    return run(
        d,
        ["./project", name, "FFF", "13", "0"],
        name + ".log",
        THRESH=525,
        SU_RUNS=d / "frames",
    )


def raw(d):
    v = action(d, "seed")
    assert "split FFF at 13 rows 97902 nonzero 0 " in v
    assert "split EEEB at 13 rows 319555 nonzero 0 " in v
    v = action(d, "direct")
    assert "split DDDBB at 12 rows 315451 nonzero 101809 " in v
    v = action(d, "square")
    assert "second equation checked on 315451 rows" in v
    verify_raw(d)


def solution(d, eq):
    assert "component 11 344503 0 " in eq
    main = "total 344503 + rank 355786 + free 221 = 700509 + 1"
    assert main in eq and "augmented 221 from 1 excluding 0" in eq
    assert "verified on all 585337 rows" in eq
    file = d / "solution.bin"
    assert file.stat().st_size == 4 + 700510 * 221
    assert (
        digest(file)
        == "a7564fc644c7adc33c88ea031755e2f91fafb7dd889ae37e52cd45d950fb2916"
    )
    with file.open("rb") as f:
        assert struct.unpack("i", f.read(4)) == (221,)
    X = np.memmap(file, np.int8, mode="r", offset=4, shape=(700510, 221))
    a = [int(i) for i in X[0]]
    assert a[0] == 62 and sum(bool(i) for i in a) == 177
    assert "image 0 : " + " ".join(str(i) for i in a) in eq
    # The added column records the coefficient of +Q1 O0 in the zero sum.
    # Scale the corresponding solution to give it coefficient one.
    inv = pow(a[0], -1, 251)
    assert inv == 166
    O1 = ((X[1:, 0].astype(np.int32) * inv + 125) % 251 - 125).astype(np.int8)
    assert np.count_nonzero(O1) == 352101
    from hashlib import sha256

    assert (
        sha256(O1.tobytes()).hexdigest()
        == "b341c12313185d03692209fd0487bf75a0d28c61042cc04406d5ac9f8b3e6b3f"
    )
    print(main, "projection", 1, "homogeneous", len(a) - 1)
    print(
        "first correction",
        len(O1),
        np.count_nonzero(O1),
        sha256(O1.tobytes()).hexdigest(),
    )


def verify_corrected(d, v):
    assert "split EEEB at 12 rows 585337 nonzero 343600 " in v
    assert "split DDDBB at 12 rows 315451 nonzero 0 " in v
    contact = column(
        d,
        "direct",
        622050,
        13931,
        "6eab184d8fdfd6556908ab94b7acfc03cd046e48509e53f6e0be165f3d6a519a",
    )
    iterate = column(
        d,
        "iterated",
        622050,
        618821,
        "860c3c4bc13dcf1f19df5be5416377683cfaa901eda1a1adb90042af8fe9dbbb",
    )
    residual = column(
        d,
        "residual",
        622050,
        618805,
        "e31a7ec6f40943ba5ce801985224f3b2b451978a091783fdaa7b836ae519fa9a",
    )
    assert not np.any((contact + iterate - residual) % 251)
    print("ordered sum", len(residual), "closure", 315451, "nonzero after split", 0)


def corrected(d):
    opts = options(d, "EEEB", 13)
    opts.update(
        FRAME_MIB=160,
        STREAM=13550,
        KEEP=615,
        CHUNK=2000,
        SLAB=394,
        PROFILE=1,
        DETAIL=1,
        LAST_Y=12,
        AUGMENT=12,
        COLUMNS=1,
        EXTRA="first.bin",
    )
    eq = run(d, ["./kernel", "table", "EEEB"], "eq.log", **opts)
    solution(d, eq)
    verify_corrected(d, action(d, "correct"))


def check(d, stage):
    prepare(d)
    source(d)
    if stage != "source":
        raw(d)
    if stage == "corrected":
        corrected(d)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--work", type=Path)
    p.add_argument(
        "--stage", choices=["source", "raw", "corrected"], default="corrected"
    )
    args = p.parse_args()
    if args.work:
        args.work.mkdir()
        check(args.work.resolve(), args.stage)
    else:
        with TemporaryDirectory() as work:
            check(Path(work).resolve(), args.stage)
