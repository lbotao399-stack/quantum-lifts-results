"""Cold, bounded-disk replay of the G2 j=36 second differential."""

import argparse
import hashlib
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = (
    "arithmetic",
    "dimensions",
    "source",
    "first",
    "corrections",
    "quantum",
    "independent",
    "target",
    "products",
    "saturation",
)


def arithmetic():
    import numpy as np

    from colour import fm
    from field import con, kernel, mm, mul8, rr

    rng = np.random.default_rng(418)
    for k in [17, 1023, 1024, 1025, 4133]:
        a, b = (rng.integers(-125, 126, size=t, dtype="b") for t in ((91, k), (k, 87)))
        a[:3] = 125
        b[:, :3] = -125
        w = (a.astype("int64") @ b.astype("int64") + 125) % 251 - 125
        assert np.array_equal(w, mm(a, b)) and np.array_equal(w, mul8(a, b))
        assert not mul8(a, b, w.astype("b"), -1).any()
    a = mul8(
        rng.integers(-125, 126, size=(667, 257), dtype="b"),
        rng.integers(-125, 126, size=(257, 534), dtype="b"),
    )
    k = kernel(con(a))
    i, j = rr(con(a), all=False)[1:]
    assert not mul8(a, k).any() and fm(a[np.ix_(i, j)]).rank() == len(i) == 257
    assert k.shape[1] == 277 and fm(k).rank() == 277
    print("field arithmetic and elimination passed")


def run_stage(name):
    if name == "arithmetic":
        return arithmetic()
    from blocks import V, W, dimensions

    if name == "dimensions":
        return dimensions()
    if name == "source":
        from ranks import source

        return source()
    if name == "first":
        from ranks import first_squeeze

        return first_squeeze()
    if name in ("corrections", "saturation"):
        from filtered import filtered

        return filtered(V if name == "corrections" else W)
    if name == "quantum":
        from native import compute

        return compute()
    if name == "independent":
        from review import review

        return review()
    if name in ("target", "products"):
        from target import target_inputs, target_products

        return target_inputs() if name == "target" else target_products()
    if name == "duals":
        from blocks import closed, labels, witness

        data = witness()
        return closed(
            W, 11, {s: data["dual_" + k] for k, s in labels.items()}, transpose=True
        )
    raise ValueError(name)


def build(d):
    compiler = os.getenv("CXX", "c++")
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lopenblas"]
    print(
        "compiler",
        subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    )
    subprocess.run(
        [
            compiler,
            "-O3",
            "-std=c++17",
            "-fPIC",
            "-shared",
            str(HERE / "field.cpp"),
            "-o",
            str(d / "field.so"),
            *blas,
        ],
        check=True,
    )


def prune(d, name):
    # Only inside the private temporary directory created by main.
    for f in d.glob("*.bin"):
        f.unlink()
    if name in ("source", "corrections", "products"):
        for f in d.glob("p*.npz"):
            m = re.fullmatch(r"p([A-Z]+)_\d+_\d+\.npz", f.name)
            if m and sum(ord(c) - 64 for c in m.group(1)) >= 10:
                f.unlink()


def main():
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quick",
        action="store_true",
        help="quantum and transpose checks only, omits characteristic-zero rank proofs",
    )
    parser.add_argument(
        "--scratch", type=Path, help="parent for a fresh temporary directory"
    )
    parser.add_argument("--stage", choices=STAGES + ("duals",), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.stage:
        run_stage(args.stage)
        return
    import flint
    import numpy as np

    print(
        "platform",
        platform.system(),
        platform.machine(),
        platform.python_version(),
        "numpy",
        np.__version__,
        "python-flint",
        flint.__version__,
        "flint",
        flint.__FLINT_VERSION__,
    )
    for f in sorted(HERE.iterdir()):
        if f.suffix in {".py", ".cpp", ".npz"}:
            print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)
    start = time.monotonic()
    with tempfile.TemporaryDirectory(dir=args.scratch, suffix=".nosync") as tmp:
        d = Path(tmp).resolve()
        build(d)
        env = dict(os.environ, G2_WORK=str(d), PYTHONHASHSEED="0")
        env.pop("PYTHONOPTIMIZE", None)
        env.pop("VERBOSE", None)
        env.pop("CHECK", None)
        for stage in (
            ("arithmetic", "quantum", "independent", "duals") if args.quick else STAGES
        ):
            t0 = time.monotonic()
            print("starting", stage, flush=True)
            subprocess.run(
                [sys.executable, "-B", "-u", str(HERE / "verify.py"), "--stage", stage],
                check=True,
                env=env,
            )
            prune(d, stage)
            print(
                "passed", stage, "seconds", round(time.monotonic() - t0, 1), flush=True
            )
    print(
        "QUICK CHECK ONLY" if args.quick else "FULL G2 D2 REPLAY PASSED",
        "seconds",
        round(time.monotonic() - start, 1),
    )


if __name__ == "__main__":
    main()
