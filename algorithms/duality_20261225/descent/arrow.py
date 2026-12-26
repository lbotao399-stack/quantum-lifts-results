"""Full first action through a smaller set of universal cochains."""

from transport import (
    HERE,
    OLD,
    PIPE,
    Path,
    TemporaryDirectory,
    call,
    code,
    old,
    sha256,
    sys,
    typ,
)


def inputs(g, r):
    import prefix

    # Prefix frames for the large split, the first target and the lower test.
    for k, t, ex in [
        (r - 1, typ("B", r), 2),
        (r - 1, typ("B", r - 1), 2),
        (r - 2, typ("C", r), 1),
    ]:
        prefix.setup(k, g)
        prefix.ends.cache_clear()
        prefix.make(g, [(code(t), sum(t) - e) for e in range(ex + 1)])


def tables(d, r):
    out = call(
        d, sys.executable, "-B", HERE / "arrow.py", "--inputs", str(r), stdout=PIPE
    )
    seq = iter(out.stdout.splitlines())
    tails = {}
    frames = {}
    for h in range(3):
        if h == 0:
            first = next(seq)
        assert first.startswith("B ")
        for _ in range(int(first.split()[1])):
            a = next(seq).split()
            y = int(a[0])
            assert int(a[1]) == len(a) - 2
            if y not in tails or len(a) > len(tails[y]):
                tails[y] = a
        for v in seq:
            a = v.split()
            if len(a) == 2:
                first = v
                break
            t, c, k = a
            assert frames.setdefault((t, c), k) == k
    with (d / "input").open("w") as f:
        print("B", len(tails), file=f)
        for y in sorted(tails):
            print(*tails[y], file=f)
        for (t, c), k in sorted(frames.items()):
            print(t, c, k, file=f)


def build(d):
    for f in [*sorted(old.SRC.glob("*.cpp")), old.SRC / "identities.py"]:
        (d / f.name).write_bytes(f.read_bytes())
    call(d, "patch", "-s", "-p0", "-i", old.THIRD)
    src = (OLD / "profiles.cpp").read_text()
    (d / "profiles.hpp").write_text(src[: src.index("int main(")])
    src = (HERE / "removal.cpp").read_text()
    (d / "maps.hpp").write_text(src[: src.index("int main(")])
    path = d / "colour.cpp"
    src = path.read_text()
    assert src.count("(sp ? c - 6 : c - 7)") == 1
    src = "extern int actual_dimension;\n" + src.replace(
        "(sp ? c - 6 : c - 7)", "(c - actual_dimension)"
    ).replace(
        "if (a[0] < 8)", "if (t[0] > actual_dimension && a[0] <= actual_dimension)"
    )
    path.write_text(src)
    (d / "induced.cpp").write_bytes((HERE / "induced.cpp").read_bytes())
    old.colour.HERE = d
    old.colour.compile_in(d, ["induced"])


def check(base, r, p):
    with TemporaryDirectory(dir=base) as sub:
        d = Path(sub)
        tables(d, r)
        run = call(
            d,
            base / "induced",
            "input",
            str(p),
            str(r),
            code(typ("B", r)),
            code(typ("C", r)),
            stdout=PIPE,
        )
        for line in run.stdout.splitlines():
            if line.startswith(("outside ", "solve ", "anticommutator ", "result ")):
                print(line, flush=True)
        assert (
            f"result {p} {r} {r} {6 if r == 5 else 4} 1 {r - 1} 1 1"
            in run.stdout.splitlines()
        )
        print(
            "hash",
            sha256(
                b"".join(
                    (d / f).read_bytes()
                    for f in ["W", "K", "V", "measured", "restricted", "relations"]
                )
            ).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    if sys.argv[1:2] == ["--inputs"]:
        inputs("B", int(sys.argv[2]))
    else:
        with TemporaryDirectory() as tmp:
            d = Path(tmp).resolve()
            build(d)
            for r in (5, 4):
                for p in (251, 239):
                    check(d, r, p)
