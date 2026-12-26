"""Build the level-34 certificates in empty scratch storage. Single worker."""

from contextlib import chdir, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import sys
from data34 import B, OPEN, name, diagram
from setup34 import run, stage, ENV

TWO = ["HCCB", "GDCB", "GEBB", "EEDB"]
ONE = ["ECCBB", "EDBBAA", "FCBBAA", "FCBBB", "GBBBAA", "GBBBB"]
TAGS = list(map(name, OPEN))
HOOKS = "HFC IDD HED GFD GEE FFE".split()


def record(s):
    print(s, flush=True)


def dims():
    # Use both computations published for nine colours.
    sys.path.insert(0, str(Path.cwd()))
    import spectrum

    with redirect_stdout(StringIO()):
        spectrum.collect()
        spectrum.first_page()
    import spin

    x = spin.allcounts(17)
    tab = {}
    for t in OPEN:
        z = [x[t, i] for i in range(8)]
        assert z == [spin.e[t].get(i, 0) for i in range(8)]
        tab[name(t)] = z
    return tab


def lines(data, prefix):
    return [s for s in data.splitlines() if s.startswith(prefix + " ")]


def triples(data):
    acc = {}
    for s in lines(data, "e2"):
        _, t, *v = s.split(" cpu ")[0].split()
        n = list(map(int, v))
        assert t not in acc and len(n) % 3 == 0
        acc[t] = [n[j : j + 3] for j in range(0, len(n), 3)]
    return acc


def checked(p, exe, targets):
    assert targets and len(set(targets)) == len(targets)
    data = run("./" + exe, "rules" + p, "b" + p, *targets)
    rows = triples(data)
    assert rows.keys() == set(targets)
    for tag, z in rows.items():
        t = diagram(tag)
        w = B[t]["checks"].get("open", [])
        if exe == "top":
            w = w[:1]
        assert w == z or not w and not any(sum(z, [])), (tag, w, z)


def previous(p):
    support = list(map(diagram, TWO))
    small = sorted(
        name(t)
        for t in B
        if (len(t) <= 3 and 10 <= sum(t) <= 14)
        or (len(t) >= 4 and sum(t) in (10, 12))
        or (
            len(t) == 4
            and sum(t) in (11, 13)
            and any(all(a <= b for a, b in zip(t, w)) for w in support)
        )
        or name(t) in ONE + ["HBBB", "FBBBB", "GBBBA"]
    )
    checked(p, "base", small)
    full = sorted(
        name(t)
        for t in B
        if sum(t) == 16 and (len(t) <= 3 or name(t) in TWO + ["FFCA", "JCBA", "KBBA"])
    )
    for tag in full:
        checked(p, "rank", [tag])
    tops = sorted(
        name(t)
        for t, v in B.items()
        if sum(t) == 16
        and len(t) == 4
        and t[3] == 1
        and name(t) not in full
        and v["checks"].get("open")
        and v["checks"]["open"][0][2]
    )
    checked(p, "top", tops)
    record("lower " + p + " " + " ".join(map(str, map(len, (small, full, tops)))))


def sector(p, tag, n):
    data = run("./rank", "rules" + p, "b" + p, tag)
    z = triples(data)[tag]
    assert len(z) == 8 and [q[0] for q in z] == n
    record("e2 " + tag + " " + " ".join(map(str, sum(z, []))))


def projections(p, tags):
    args = ("rules" + p, "b" + p)
    for excess in (1, 3, 5):
        for t in tags:
            z = run("./fast", *args, t, SHORT="1", EXCESS=str(excess))
            for l in lines(z, "op"):
                a = l.split()[:-2]
                assert len(a) == 9 and a[1] == t and int(a[2]) == excess
                assert a[3] == a[4] and a[5] == a[6], a
                record(" ".join(a))
    for s in run("./second", *args, "HED").splitlines():
        record(s)
    for s in run("./spectator", *args, *HOOKS).splitlines():
        record(s)
    for s in sorted(lines(run("./short", *args), "nonquadratic")):
        record(s)


def pair_receipt(t, data):
    # Both choices of endpoint sections must reach the full upper bounds.
    for key in ("terminal", "one", "ranks", "primary", "single", "sample"):
        found = lines(data, key)
        assert found
        for row in found:
            record(" ".join(row.split()))
    z = lines(data, "final")
    assert len(z) == 1
    record(t + " " + " ".join(z[0].split()[:-2]))


def products(p):
    args = ("rules" + p, "b" + p)
    for s in lines(run("./one", *args, *ONE), "pair"):
        record(s)
    for tag in TWO:
        pair_receipt(tag, run("./products", *args, tag))


def main():
    if sys.argv[1:]:
        raise ValueError("run without options")
    ENV.pop("DIRECT", None)
    with TemporaryDirectory(suffix=".nosync") as w, chdir(w):
        stage()
        counts = dims()
        for p in ("251", "239"):
            record("prime " + p)
            previous(p)
            for t in TAGS:
                sector(p, t, counts[t])
            projections(p, TAGS)
            products(p)


if __name__ == "__main__":
    main()
