"""All local recouplings versus the full highest-vector construction."""

import os
from pathlib import Path
import subprocess
import sys
import hashlib

here = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("enable assertions")
for f in sorted(here.glob("*.py")):
    print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name, flush=True)
for kind, degree in [("G2", 18), ("A3", 15), ("D4", 8), ("F4", 6)]:
    for p in (251, 239):
        env = dict(
            os.environ,
            OPENBLAS_NUM_THREADS="1",
            OMP_NUM_THREADS="1",
            ROOTS=kind,
            PRIME=str(p),
        )
        subprocess.run(
            [sys.executable, "-B", "compare.py", str(degree)],
            cwd=here,
            env=env,
            check=True,
        )
