"""Two finite fields and independent elimination of the classical ideal splits."""

import csv
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from flint import nmod_mat

from charges import HERE, OLD, code, sizes, changes
from prefixes import start
import recompute as old

call = old.colour.command
FIELDS = "group rank s diagram Y dimension split sha256_251 sha256_239".split()
TABLE = HERE / "minors.csv"


def compile_in(d):
    # The old fourth-excess rule only requires three-row Taylor diagrams.
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    for f in (old.THIRD, OLD / "four.patch"):
        call(d, "patch", "-s", "-p0", "-i", f)
    src = (OLD / "profiles.cpp").read_text()
    mark = 'if (sp && y0 == 12 && t == shape("IEB"))\n      d = y0;'
    assert src.count(mark) == 1
    src = src.replace(mark, "if (n == y0 + 5) d = n - 4;")
    # No symbol rank is used to infer a defect. Symbols on the one new
    # symplectic kernel are tested separately by the diagonal construction.
    src = (
        src[: src.index("      if (!(y % 2)")]
        + src[src.index('      cout << "image "') :]
    )
    (d / "splits.cpp").write_text(src)
    old.colour.HERE = d
    old.colour.compile_in(d, ["splits"])


def jobs():
    for (g, r, s), seq in sorted(
        changes().items(), key=lambda v: (v[0][2], -v[0][1], v[0][0]), reverse=True
    ):
        # Bound the temporary prefix tables. Each shape has its own frame.
        n = {0: 3, 1: 6}.get(s, 24)
        for i in range(0, len(seq), n):
            yield g, r, s, seq[i : i + n]


def extract(work, key, seq, p):
    g, r, s = key
    labels = list(map(code, seq))
    with TemporaryDirectory(dir=work) as sub:
        d = Path(sub)
        with (d / "input").open("w") as f:
            call(
                d,
                sys.executable,
                "-B",
                HERE / "prefixes.py",
                str(r),
                g,
                *labels,
                stdout=f,
            )
        with (d / "trace").open("w") as f:
            call(d, work / "splits", "input", str(p), str(2 * r + 2), *labels, stdout=f)
        found = {}
        for line in (d / "trace").read_text().splitlines():
            if line.startswith("image "):
                _, label, y, h, n, a, *_ = line.split()
                assert (label, int(y)) not in found
                found[label, int(y)] = tuple(map(int, (h, n, a)))
        out = []
        for t in seq:
            dims = sizes(g, r, t)
            label = code(t)
            for y in range(start(r, t), sum(t) + 1):
                h, n, a = found.pop((label, y))
                i = y - 2 * r - 2
                assert h == dims[i] and n == (dims[i + 1] if i + 1 < len(dims) else 0)
                f = d / (label + "-" + str(y) + ".split")
                # Exact independent elimination. Reinterpret the native signed bytes.
                raw = f.read_bytes()
                assert len(raw) == h * n
                if h * n:
                    b = nmod_mat(n, h, list(memoryview(raw).cast("b")), p)
                    assert b.rank() == a
                    del b
                else:
                    assert not a
                out.append([g, r, s, label, y, h, a, sha256(raw).hexdigest()])
        assert not found
        return out


def group(work, g, r, s, seq):
    a, b = (extract(work, (g, r, s), seq, p) for p in (251, 239))
    assert [v[:-1] for v in a] == [v[:-1] for v in b]
    return [v + [w[-1]] for v, w in zip(a, b, strict=True)]


def check(out, write=False):
    data = sorted(out)
    if write:
        with TABLE.open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows([FIELDS, *data])
    with TABLE.open(newline="") as f:
        assert list(csv.reader(f)) == [FIELDS, *[list(map(str, v)) for v in data]]
    print(len(data), "split slices", sha256(TABLE.read_bytes()).hexdigest())


def run(write=False):
    out = []
    with TemporaryDirectory() as t:
        d = Path(t).resolve()
        compile_in(d)
        for g, r, s, seq in jobs():
            out.extend(group(d, g, r, s, seq))
            print(g, r, s, *map(code, seq), flush=True)
    check(out, write)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise RuntimeError("enable assertions")
    run(bool(sys.argv[1:]))
