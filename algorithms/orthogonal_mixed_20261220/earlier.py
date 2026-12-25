"""Restore just the pinned public lower-page inputs in temporary storage."""
import argparse
from hashlib import sha1, sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
REVISION = "6a6f5a708ab1f73f00f8baafd9a133e824fe8238"
ARCHIVE = "algorithms/dual_singlets_20261118/"
INPUTS = json.loads((HERE / "archive.json").read_text())
RUNS = {
    "first": ("scalar_multipliers/verify.py",
              "7ec88e3eadf901ee504f3551a3daca349dde5c3993d953fdc94c4901f4fa6f7b"),
    "raising": ("scalar_multipliers/raising.py",
                "e3491c244123c8e98722da79a6f2947ae668e9aacc2ffbf627c2a9412141eb3e"),
    "single": ("one_scalar/verify.py --rebuild",
               "b78fa3ba5bd9fa105a925c125b814152417fd66de7dba9a9fb294ecf3f0677e2"),
    "rebuilt": ("quadratic_so13/replay.py --rebuild",
                "d40b215ff0ec6e524684df715c8a6b62d72f8ffe32b9cbf203dd1534f92097a7"),
    "double": ("quadratic_so13/replay.py --native --components sample",
               "6525305e691c8196ba308b520470d8f4f73c8fff7718e9888fda69e56d127450"),
}


def restore(dest, source):
    for name, digest in INPUTS.items():
        if source is None:
            data = subprocess.check_output(
                ["git", "cat-file", "blob", REVISION + ":" + ARCHIVE + name], cwd=HERE)
        else:
            data = (source / name).read_bytes()
        assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == digest
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="dual_singlets_20261118 at the pinned revision")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--only", nargs="+", choices=list(RUNS))
    args = parser.parse_args()
    assert args.workers >= 1
    with TemporaryDirectory() as temp:
        base = Path(temp)
        restore(base, args.archive)
        native = HERE.parent / "orthogonal_extremal_first_20261203/native_inputs"
        runtime = HERE.parent / "su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
        env = os.environ.copy()
        env["N4_TRACE_RUNTIME"] = str(runtime)
        env["PYTHONPATH"] = os.pathsep.join(map(str, [base, native, runtime] + sys.path))
        cwd = base / "orthogonal_glueballs"
        for label in args.only or RUNS:
            command, expected = RUNS[label]
            cmd = [sys.executable, "-B", *command.split()]
            if label not in ("raising", "first"):
                cmd.extend(["--workers", str(args.workers)])
            data = subprocess.check_output(cmd, env=env, cwd=cwd)
            if label == "first":
                assert data == (cwd / "scalar_multipliers/first.json").read_bytes()
                assert json.loads(data)["so13_quadratic"] == [
                    ["-60", "120", "1080"], ["-30", "60", "540"]]
            assert sha256(data).hexdigest() == expected, label
            print(label, expected, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
