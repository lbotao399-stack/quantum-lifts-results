"""Run the full DDD test and two mixed-shape controls in both colours."""

import sys
from hashlib import sha256
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "transfer"))
from verify import build, run, table, PY  # noqa: E402

if not __debug__:
    raise RuntimeError("enable assertions")


def check(d):
    for name in ("check.cpp", "flow.hpp", "direct.hpp"):
        shutil.copyfile(HERE / name, d / name)
    build(d, ("check",))
    for n in (3, 4):
        with TemporaryDirectory(dir=d) as work:
            w = Path(work)
            if n == 3:
                table(w)
                known = (w / "casimir").read_bytes()
            else:
                run(w, [*PY, HERE / "colour4.py", w / "table"])
                assert (
                    sha256((w / "table").read_bytes()).hexdigest()
                    == "d39d6c1552a70f9d88408d2024b1b91b78c57d0a1343acf87e88a86b20148d65"
                )
            run(w, [*PY, HERE.parent / "transfer/casimir.py", w, str(n)])
            if n == 3:
                assert (w / "casimir").read_bytes() == known
            print(
                "Casimir hash",
                n,
                sha256((w / "casimir").read_bytes()).hexdigest(),
                flush=True,
            )
            v = run(w, [d / "check"], d / ("result" + str(n)), THRESH=645)
            rows = [
                s
                for s in v.splitlines()
                if s.startswith("checked ") or " columns " in s
            ]
            assert len(rows) == 15
            assert rows[0] == f"checked {n} 0 active together " + str(
                {3: 471, 4: 1193}[n]
            )
            assert (
                rows[4]
                == {
                    3: "second_Ward columns 1072 entries 25173 active 524",
                    4: "second_Ward columns 3920 entries 188883 active 1412",
                }[n]
            )
            print(*rows, sep="\n", flush=True)


if __name__ == "__main__":
    with TemporaryDirectory() as root:
        check(Path(root).resolve())
