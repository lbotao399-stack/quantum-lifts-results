"""Use the previous window's weight and product routines with the enlarged limits."""

import hashlib
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copyfile

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "so9_sp4_window_20261221"
SP = ROOT.parent / "sp4_33_20261221"
SO = ROOT.parent / "so9_window_20261221"

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--audit"]):
        raise ValueError("enable assertions")
    with TemporaryDirectory() as d:
        base = Path(d)
        for s in ["compare", "physical", "saturation", "products"]:
            copyfile(OLD / (s + ".py"), base / (s + ".py"))
        copyfile(ROOT / "channels.py", base / "channels.py")
        subprocess.run(
            ["patch", "-s", "-p0", "-i", ROOT / "level33.patch"], cwd=base, check=True
        )
        for f in [
            *sorted(base.glob("*.py")),
            ROOT / "run.py",
            ROOT / "level33.patch",
            SO / "audit.py",
            SP / "data/cartan.txt",
            SO / "data/so9.json.gz",
            SP / "data/sp4.json.gz",
            SO / "data/so9.csv.gz",
            SP / "data/sp4.csv.gz",
        ]:
            print(hashlib.sha256(f.read_bytes()).hexdigest(), f.name)

        def call(script, *args):
            subprocess.run(
                [
                    sys.executable,
                    "-Bu",
                    *args,
                    script + ".py",
                    *(["--record"] if "--record" in sys.argv else []),
                ],
                cwd=base,
                env=dict(os.environ, PAIR_ROOT=str(ROOT)),
                check=True,
            )

        if "--audit" not in sys.argv:
            call("compare")
        call("physical", "-S")
