"""Rebuild all extra relation minors. The compact results are in cusp-receipt.txt."""

from contextlib import redirect_stdout
from hashlib import sha256
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import cusp

HERE = Path(__file__).resolve().parent
SO = cusp.ALG / "so9_sp4_marked_20261221"
SU = cusp.QUANTUM


def replace_once(source, old, new):
    assert source.count(old) == 1, old
    return source.replace(old, new)


def signed(work):
    # The upstream driver accepts target dimensions in EXPECT. Force the
    # specified targets to be generated even where the old shift test was empty.
    expect = cusp.signed()
    driver = SO / "common/generate.py"
    source = replace_once(
        driver.read_text(),
        'source += f"\\nresult = build()',
        """source = source.replace("if t not in shifts and", "if t not in "+repr(set(EXPECT))+" and t not in shifts and")
            source += f"\\nresult = build()""",
    )
    source = replace_once(
        source, 'print("ALL 18 INPUTS CHECKED")', 'print("verified",len(EXPECT))'
    )
    space = dict(__file__=str(driver), __name__="signed_cusp")
    exec(compile(source, str(driver), "exec"), space)
    space["EXPECT"] = expect
    space["generate"](work)


def matrix(prime):
    # Retain the previous rational upper bounds and every assertion in the
    # relation engine. Only the input selection and integer storage change.
    keys = cusp.unitary()
    nodes = cusp.closure(keys)
    cusp.base.candidates = lambda: keys
    cusp.base.scope = lambda: nodes
    sys.argv = [str(SU / "relations.py"), str(prime)]
    source = (SU / "relations.py").read_text()
    source = replace_once(
        source,
        "op.P = P",
        """op.P = P
def compact_flint(m):
    u = np.asarray(m)
    if u.dtype != np.uint8:
        assert u.min(initial=0) >= 0 and u.max(initial=0) < P
        u = u.astype(np.uint8)
    return op.nmod_mat(*m.shape, u.tobytes(), P)
op.flint = compact_flint""",
    )
    source = replace_once(
        source,
        "raw.append(X)",
        "assert X.min(initial=0) >= 0 and X.max(initial=0) < P\n"
        "                raw.append(X.astype(np.uint8))",
    )
    source = replace_once(
        source,
        "np.array(row.tolist()[:nr], dtype=np.int64)",
        "np.fromiter(map(int, row), dtype=np.int64, count=nr*width)",
    )
    space = dict(__file__=sys.argv[0], __name__="__main__")
    exec(compile(source, sys.argv[0], "exec"), space)


def unitary(work):
    import run as engine

    keys = cusp.unitary()
    nodes = cusp.closure(keys)
    engine.candidates = lambda: keys
    engine.scope = lambda: nodes
    call = engine.call

    def execute(path, command, *args, **kwargs):
        if SU / "relations.py" in command:
            command = [*engine.PY, Path(__file__).resolve(), "matrix", command[-1]]
        call(path, command, *args, **kwargs)

    engine.call = execute
    engine.pins()
    execute(work, [*engine.PY, SU / "counts.py"])
    execute(work, [*engine.PY, SU / "tests.py"])
    engine.build(work)
    for p in (251, 239):
        engine.generated(work, p)
    print("verified", len(keys))


def clean(mode, lines):
    out = []
    keys = cusp.unitary()
    with redirect_stdout(io.StringIO()):
        tests = cusp.signed()
    verified = []
    records = {}
    for line in lines:
        if line.startswith(
            ("prime ", "nodes, ", "planes ", "table ", "routes ", "operations ")
        ):
            out.append(line)
        elif line.startswith("verified "):
            verified.append(int(line.split()[1]))
            out.append(line)
        elif line.startswith("end "):
            _, t, y, rest = line.split(" ", 3)
            key = t, int(y)
            if key not in keys:
                continue
            rank = tuple(map(int, rest.split()[-4:]))
            assert rank[0] == sum(h for _, _, h in cusp.base.parents(t, key[1]))
            assert rank[2] == cusp.base.rows[t]["stable"][key[1]]
            assert rank[3] == int(key == ("CCCBBB", 10))
            assert rank[0] == sum(rank[1:])
            records.setdefault(key, []).append(rank)
            out.append(line)
        elif line.split(" ", 1)[0] in tests and "generated" in line:
            key = line.split()[0]
            assert line.endswith(f"{tests[key]}]")
            records.setdefault(key, []).append(line)
            out.append(line)
        elif line.startswith(("SU ", "relation (", "signed kernel counts", "SU3 ")):
            out.append(line)
    assert verified == ([251, 239, len(keys)] if mode == "unitary" else [len(tests)])
    assert set(records) == (keys if mode == "unitary" else set(tests))
    assert all(len(v) == 2 and v[0] == v[1] for v in records.values())
    print(mode, "verified inputs", len(records))
    for line in out:
        print(line)


def main(modes):
    for path in [
        Path(__file__),
        HERE / "cusp.py",
        SO / "common/generate.py",
        SO / "planes/span.py",
        SU / "relations.py",
        SU / "primary.py",
    ]:
        print(
            sha256(path.read_bytes()).hexdigest(),
            path.relative_to(cusp.ALG),
            flush=True,
        )
    for mode in modes:
        assert mode in ("unitary", "signed")
        with TemporaryDirectory() as folder:
            path = Path(folder).resolve()
            output = path / "log"
            with output.open("w") as f:
                try:
                    subprocess.run(
                        [
                            sys.executable,
                            "-Bu",
                            Path(__file__).resolve(),
                            "replay",
                            mode,
                        ],
                        stdout=f,
                        cwd=path,
                        check=True,
                    )
                except subprocess.CalledProcessError:
                    print(output.read_text()[-2500:], file=sys.stderr)
                    raise
            clean(mode, output.read_text().splitlines())


if __name__ == "__main__":
    if sys.argv[1:2] == ["matrix"]:
        matrix(int(sys.argv[2]))
    elif sys.argv[1:2] == ["replay"]:
        {"unitary": unitary, "signed": signed}[sys.argv[2]](Path.cwd())
    else:
        main(sys.argv[1:] or ["signed", "unitary"])
