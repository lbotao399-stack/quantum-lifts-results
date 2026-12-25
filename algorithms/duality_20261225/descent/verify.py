"""Check both rank comparisons, including the measured primitive line."""

from pathlib import Path
from hashlib import sha256
import sys
import subprocess

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    want = (HERE / "checks.txt").read_bytes()
    body = []
    for name in ("transport.py", "arrow.py"):
        data = subprocess.check_output([sys.executable, "-Bu", HERE / name], cwd=HERE)
        body.append(data)
        assert want.startswith(b"\n".join(body))
        print(name, sha256(data).hexdigest(), flush=True)
    assert want == b"\n".join(body)
    print("both maps checked", sha256(want).hexdigest())
