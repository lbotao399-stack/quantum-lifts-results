"""Regenerate the complete classical, stable-image and product windows."""

import argparse
import gzip
import hashlib
import json
import os
import platform
from pathlib import Path
import subprocess
import sys
import tempfile
import time

from aggregate import DATA, LIMIT, expand

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "g2_d2_20261219"
OUT = HERE / "data"


def report(N):
    files = [
        HERE / s
        for s in [
            "verify.py",
            "colour.py",
            "characters.py",
            "chain.py",
            "classical.py",
            "insert.cpp",
            "aggregate.py",
        ]
    ]
    files.extend(
        BASE / s
        for s in [
            "young.py",
            "field.py",
            "field.cpp",
            "linear.py",
            "first_order.py",
            "products.py",
        ]
    )
    files.append(DATA / f"su{N}-cochains.csv.gz")
    for f in files:
        print(
            hashlib.sha256(f.read_bytes()).hexdigest(),
            f.relative_to(HERE.parent),
            flush=True,
        )


def collect(N, record, result):
    raw = result.read_bytes()
    data, summary = expand(N, json.loads(raw))
    summary["diagram_sha256"] = hashlib.sha256(raw).hexdigest()
    print(json.dumps(summary, sort_keys=True))
    if record:
        OUT.mkdir(exist_ok=True)
    for ext, value in [
        (".json.gz", raw),
        (".csv.gz", data),
        (
            "-summary.json",
            (json.dumps(summary, indent=2, sort_keys=True) + "\n").encode(),
        ),
    ]:
        name = OUT / (f"su{N}" + ext)
        if record:
            name.write_bytes(
                gzip.compress(value, compresslevel=9, mtime=0)
                if ext.endswith(".gz")
                else value
            )
        saved = name.read_bytes()
        assert (gzip.decompress(saved) if ext.endswith(".gz") else saved) == value, name
        print("matched", name.name, len(value), hashlib.sha256(value).hexdigest())


def replay(N, args):
    start = time.monotonic()
    report(N)
    with tempfile.TemporaryDirectory(dir=args.scratch, suffix=".nosync") as td:
        d = Path(td).resolve()
        compiler = os.environ.get("CXX", "c++")
        blas = (
            ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
        )
        print(
            "compiler",
            subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
            flush=True,
        )
        subprocess.run(
            [
                compiler,
                "-O3",
                "-std=c++17",
                "-fPIC",
                "-shared",
                str(HERE / "insert.cpp"),
                "-o",
                str(d / "field.so"),
                *blas,
            ],
            check=True,
        )
        env = dict(
            os.environ, G2_WORK=str(d), WINDOW_COLOURS=str(N), PYTHONHASHSEED="0"
        )
        for flag in ["PYTHONOPTIMIZE", "VERBOSE", "CHECK"]:
            env.pop(flag, None)
        target = d / "series.json"
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-u",
                str(HERE / "classical.py"),
                str(LIMIT[N] // 2),
                "1",
                str(target),
            ],
            env=env,
            check=True,
        )
        print(
            "cache bytes",
            sum(f.stat().st_size for f in d.iterdir() if f.is_file()),
            flush=True,
        )
        collect(N, args.record, target)
    print(
        f"SU({N}) COMPLETE WINDOW PASSED",
        round(time.monotonic() - start, 1),
        "seconds",
        flush=True,
    )


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--colours", type=int, choices=[3, 4], help="default runs both sequentially"
    )
    p.add_argument("--scratch", type=Path, help="parent of private temporary directory")
    p.add_argument(
        "--record",
        action="store_true",
        help="write the generated data before comparison",
    )
    args = p.parse_args()
    import flint
    import numpy

    print(
        platform.system(),
        platform.machine(),
        platform.python_version(),
        "numpy",
        numpy.__version__,
        "python-flint",
        flint.__version__,
        "flint",
        flint.__FLINT_VERSION__,
    )
    for N in [args.colours] if args.colours else [3, 4]:
        replay(N, args)


if __name__ == "__main__":
    main()
