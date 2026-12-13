"""Build every literal differentiated-scalar ghost factor over the rationals."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import subprocess
from time import monotonic_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(data):
    return sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE / "data/marked-ghosts.txt.gz")
    parser.add_argument("--receipt", type=Path, default=HERE / "build-receipt.json")
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    source = ROOT / "algorithms/f4_to80_20261213/data"
    manifest = json.loads((source / "manifest.json").read_text())
    raw = (source / "exact.json.gz").read_bytes()
    assert digest(raw) == manifest["archives"]["exact.json.gz"]["sha256"]
    files = json.loads(gzip.decompress(raw))
    for name in ("colour.dat", "exact-seeds.txt", "exact-kernels.json"):
        content = files[name].encode()
        assert digest(content) == manifest["files"][name]
        (work / name).write_bytes(content)
    assert digest((work / "exact-kernels.json").read_bytes()) == \
        "75c2103c137bc11427a3a3fa388ad89c0406bcec80d9587284e9098369eff98c"
    measurements = []
    commands = [
        ("compile", ["g++", "-std=c++17", "-O3", str(HERE / "marked_ghost.cpp"),
                     "-lgmpxx", "-lgmp", "-o", str(work / "marked-ghost")]),
        ("build", [str(work / "marked-ghost"), "exact-seeds.txt", "marked-ghosts.txt"]),
    ]
    for stage, command in commands:
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        started = monotonic_ns()
        with (work / (stage + ".log")).open("w") as output, \
                (work / (stage + ".stderr")).open("w") as errors:
            result = subprocess.run(command, cwd=work, stdout=output, stderr=errors)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        measurements.append({"stage": stage, "exit_code": result.returncode,
                             "elapsed_nanoseconds": monotonic_ns() - started,
                             "reported_user_seconds": repr(after.ru_utime - before.ru_utime),
                             "reported_system_seconds": repr(after.ru_stime - before.ru_stime),
                             "children_peak_resident_kib": after.ru_maxrss})
        assert result.returncode == 0, (stage, result.returncode, (work / (stage + ".stderr")).read_text()[-3000:])
        print(json.dumps(measurements[-1]), flush=True)
    native = (work / "marked-ghosts.txt").read_bytes()
    packed = gzip.compress(native, mtime=0)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(packed)
    receipt = {"passed": True, "source_commit": "b8e9d896e97bfe01d2b9591e25e8103d516b0cf4",
               "input_rational_certificate_sha256": digest((work / "exact-kernels.json").read_bytes()),
               "output_sha256": digest(packed), "output_uncompressed_sha256": digest(native),
               "output_compressed_bytes": len(packed), "output_uncompressed_bytes": len(native),
               "source_sha256": {str(path.relative_to(ROOT)): digest(path.read_bytes()) for path in (
                   HERE / "marked_ghost.cpp", HERE / "build.py",
                   ROOT / "algorithms/f4_to80_20261213/ghost4_exact.cpp",
                   ROOT / "algorithms/f4_seventh_extension_20261212/core.h",
                   ROOT / "algorithms/f4_seventh_extension_20261212/big.h")},
               "measurements": measurements,
               "production_summary": (work / "build.stderr").read_text().splitlines()[-1],
               "normalization": "Original inverse trace metric B^{ab}; the stored common denominator includes the factor two in the inherited integer table.",
               "scope": "Complete marked ghost factors only. Nine-scalar tensors, full matter/marked contraction, both homogeneous changes, and both compatibility rows remain.",
               "score_credit": 0}
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")
    print(receipt["production_summary"], flush=True)


if __name__ == "__main__":
    main()
