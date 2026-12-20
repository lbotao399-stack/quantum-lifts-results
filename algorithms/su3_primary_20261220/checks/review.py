"""Verify the serialized mixing columns against the exact unpartitioned Gram action."""

from pathlib import Path
from hashlib import sha256
import gzip
import json
import os
import subprocess
import sys
import tempfile
import zipfile

here = Path(__file__).resolve().parent
base = here.parent


def digest(x):
    return sha256(x).hexdigest()


def review(directory):
    data = json.loads((base / "radial.json").read_bytes())
    for path, tag in data["inputs"].items():
        assert digest((base.parents[1] / path).read_bytes()) == tag
    default = "/opt/homebrew" if sys.platform == "darwin" else "/usr"
    prefix = Path(os.getenv("GMP_PREFIX", default))
    with tempfile.TemporaryDirectory(dir=directory) as wd:
        f = Path(wd) / "check"
        subprocess.run(
            [
                os.getenv("CXX", "c++"),
                "-O3",
                "-std=c++20",
                "-I" + str(prefix / "include"),
                "-L" + str(prefix / "lib"),
                here / "review.cpp",
                "-lgmpxx",
                "-lgmp",
                "-o",
                f,
            ],
            check=True,
        )
        zeros = full = 0
        for key, item in data["exact"].items():
            print(key, flush=True)
            rows = directory / "rational" / (key + ".rows")
            assert digest(rows.read_bytes()) == item["lower_triangle_sha256"]
            payload = gzip.decompress(
                (directory / "rational" / (key + ".json.gz")).read_bytes()
            )
            assert digest(payload) == item["uncompressed_sha256"]
            coef = json.loads(payload)
            for k in ("pivots", "name", "dimensions", "gram", "denominator"):
                assert coef[k] == item[k]
            with open(Path(wd) / "coefficients", "w") as out:
                print(item["polarization_denominator"], coef["denominator"], file=out)
                print(*coef["pivots"], file=out)
                for r in coef["numerator"] + coef["gram"]:
                    print(*r, file=out)
            subprocess.run([f, rows, Path(wd) / "coefficients"], check=True)
            zeros += item["verified_equations"]
            full += len(item["gram"]) ** 2
        assert zeros == 72584 and full == 236
        print("all", zeros, "orthogonalities and", full, "form entries passed")
    if len(sys.argv) == 3:
        dest = Path(sys.argv[2])
        with zipfile.ZipFile(dest, "x") as z:
            for name in (
                "README.md",
                "RADIAL.md",
                "WARD.md",
                "CHANNEL.md",
                "radial.json",
                "census.json",
                "return.json",
                "comparison/result.json",
            ):
                z.write(base / name, name, compress_type=zipfile.ZIP_DEFLATED)
            for key in data["exact"]:
                name = key + ".json.gz"
                z.write(directory / "rational" / name, "rational/" + name)
        with zipfile.ZipFile(dest) as z:
            assert z.testzip() is None
        print("columns archive", digest(dest.read_bytes()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    review(Path(sys.argv[1]).resolve())
