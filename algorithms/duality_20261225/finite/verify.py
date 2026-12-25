"""Run the finite-group checks with the standard library."""

from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise RuntimeError("enable assertions and supply no arguments")
    for t in ("mixed", "characters", "fan", "walls"):
        result = subprocess.check_output([sys.executable, "-BSu", t + ".py"], cwd=HERE)
        assert result == (HERE / (t + ".txt")).read_bytes(), t
        print(t, sha256(result).hexdigest())
