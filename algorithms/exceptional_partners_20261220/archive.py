"""Replay the extant G2 single-charge checks, including the orientation test."""

import argparse
from hashlib import sha1, sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
REVISION = "97aafa6b253c479ef6370844151af51134b2684c"
INPUTS = json.loads((HERE / "archive.json").read_text())


def restore(dest, source):
    for name, oid in INPUTS.items():
        if source is None:
            data = subprocess.check_output(
                ["git", "cat-file", "blob", REVISION + ":" + name], cwd=HERE
            )
        else:
            data = (source / name).read_bytes()
        assert sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == oid
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive", type=Path, help="repository root at the pinned revision"
    )
    args = parser.parse_args()
    runtime = (
        HERE.parent / "su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    )
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(map(str, [runtime] + sys.path))
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        restore(root, args.archive)
        for name, target in [
            ("current_span", "protected_source_span_20261120"),
            ("s3_currents", "S3_incoming_currents_20261118"),
            ("superfield_sign", "superfield_sign_20261118"),
        ]:
            dest = root / (name + ".json")
            cmd = [
                sys.executable,
                "-B",
                "algorithms/verify_g2_" + name + ".py",
                "--output",
                str(dest),
            ]
            if name == "s3_currents":
                cmd.append("--recompute-ranks")
            subprocess.run(
                cmd, check=True, cwd=root, env=env, stdout=subprocess.DEVNULL
            )
            assert (
                dest.read_bytes()
                == (root / "data" / ("N4_G2_" + target + ".json")).read_bytes()
            )
            print(name, sha256(dest.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
