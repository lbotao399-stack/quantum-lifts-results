"""The three-colour discriminant, projection, and two transported functional rows."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import bridge

HERE = Path(__file__).resolve().parent


def expansion():
    # t,s and their L2,L3,L3L2 components. Sorted odd variables anticommute.
    def normalize(word):
        odd = [v for v in word if v[-1] in "23"]
        if len(set(odd)) != len(odd):
            return 0, ()
        return bridge.sign(odd), tuple(sorted(word))

    def tidy(f):
        return {word: c for word, c in f.items() if c}

    def add(*pairs):
        out = Counter()
        for c, p in pairs:
            for word, v in p.items():
                out[word] += c * v
        return tidy(out)

    def mul(*args):
        f = {(): 1}
        for g in args:
            k = Counter()
            for x, a in f.items():
                for y, b in g.items():
                    sign, word = normalize(x + y)
                    k[word] += sign * a * b
            f = tidy(k)
        return f

    def translate(p, slot):
        out = Counter()
        for w, v in p.items():
            for j, name in enumerate(w):
                if len(name) == 1:
                    nxt = name + slot
                    t = 1
                elif name[-1] in "23" and name[-1] != slot:
                    nxt = name[0] + "w"
                    t = 1 if slot == "3" else -1
                else:
                    continue
                c, word = normalize(w[:j] + (nxt,) + w[j + 1 :])
                out[word] += t * c * v * (-1) ** sum(x[-1] in "23" for x in w[:j])
        return tidy(out)

    t = {("t",): 1}
    s = {("s",): 1}
    p = add((3, mul(t, t)), (1, s))
    q = add((-2, mul(t, t, t)), (2, mul(t, s)))
    delta = add((4, mul(p, p, p)), (-27, mul(q, q)))
    sep = add((9, mul(t, t)), (-1, s))
    assert delta == mul({(): 4}, s, sep, sep)
    hair = translate(translate(delta, "2"), "3")
    assert add((1, hair), (1, translate(translate(delta, "3"), "2"))) == {}
    for r, poly in enumerate(({(): 1}, hair, mul(hair, hair))):
        assert all(
            len([v for v in word if v[0] == "t"])
            + 2 * len([v for v in word if v[0] == "s"])
            == 6 * r
            for word in poly
        )
        rem = {word: c for word, c in poly.items() if not set(word) & {"s", "s2", "s3"}}
        assert rem == {("sw",) * r + ("t",) * (4 * r): 324**r}
        top = {
            word: c
            for word, c in poly.items()
            if word.count("t") == 4 * r and not set(word) & {"t2", "t3", "tw"}
        }
        assert top == rem
        print(
            "copies, terms, block coefficient:", r, len(poly), next(iter(rem.values()))
        )
    # At block length eleven, deg_theta=20 or 21 imposes 2m+translations=0 or 1.
    assert {(m, v) for m in range(3) for v in range(4) if 2 * m + v <= 1} == {
        (0, 0),
        (0, 1),
    }
    return next(iter(top.values()))


def two_rows():
    # Formal ordered dual rows. A word (row, operators...) acts rightmost first.
    # a and b include the singlet projection, odd triple translate and jet conversion.
    # c_i = i-th filtered restriction coefficient, g_i = three-colour operator.
    # q_i is the small operator. Eliminate in this order, keeping terms distinct.
    rules = {
        ("c0", "g0"): [(1, ("q0", "c0"))],
        ("c0", "g1"): [(1, ("q1", "c0")), (1, ("q0", "c1")), (-1, ("c1", "g0"))],
        ("c0", "g2"): [
            (1, ("q2", "c0")),
            (1, ("q1", "c1")),
            (1, ("q0", "c2")),
            (-1, ("c1", "g1")),
            (-1, ("c2", "g0")),
        ],
        ("b", "q0"): [],
        ("b", "q1"): [(-4, ("a", "q0"))],
        ("b", "q2", "c0", "U"): [],
        ("g0", "U"): [],
    }

    def reduce(*terms):
        p = Counter()
        stack = list(terms)
        while stack:
            v, word = stack.pop()
            for old, changes in rules.items():
                loc = next(
                    (i for i in range(len(word)) if word[i : i + len(old)] == old), None
                )
                if loc is not None:
                    stack.extend(
                        (u * v, word[:loc] + new + word[loc + len(old) :])
                        for u, new in changes
                    )
                    break
            else:
                p[word] += v
        return {word: c for word, c in p.items() if c}

    assert not reduce((1, ("b", "c0", "g0")))
    assert not reduce(
        (1, ("b", "c0", "g1")), (4, ("a", "c0", "g0")), (1, ("b", "c1", "g0"))
    )
    answer = reduce(
        (1, ("b", "c0", "g2", "U")),
        (4, ("a", "c0", "g1", "U")),
        (1, ("b", "c1", "g1", "U")),
    )
    assert answer == {("a", "q1", "c0", "U"): 4}
    print("pulled rows, second residual:", answer)


def published_inputs(base):
    for line in (HERE / "inputs.sha256").read_text().splitlines():
        digest, name = line.split()
        assert sha256((base / name).read_bytes()).hexdigest() == digest
    rows = (base / "tower" / "second.tsv").read_text().splitlines()[1:]
    support = Counter()
    active = Counter()
    nonzero = Counter()
    for row in rows:
        w, *weights = row.split("\t")
        v = w.split()
        dot = tuple(sorted(len(s) - len(s.rstrip("+-")) for s in v if s[-1] in "+-"))
        support[dot] += 1
        length = 13 if sum(dot) == 2 else 12
        if sum(int(i) for i in weights):
            nonzero[dot] += 1
            if len(v) <= length:
                active[dot] += 1
    assert support == {(1, 1): 47, (1, 1, 1, 1): 63, (1, 1, 2): 2}
    assert sum(n for dot, n in nonzero.items() if sum(dot) == 4) == 62
    assert active == {(1, 1): 47, (1, 1, 1, 1): 37, (1, 1, 2): 1}
    assert all(len(dot) > 2 for dot in active if sum(dot) == 4)
    assert "1 5056 -247726080" in (base / "tower" / "second.log").read_text()
    print("published inputs verified, derivative support:", sorted(support.items()))
    print("nonzero rows after length cut:", sorted(active.items()))


def run(base=None):
    if base is not None:
        published_inputs(base)
    square = expansion()
    ratios = bridge.run()
    two_rows()
    # Four columns in the published A Q1 table at the first excitation.
    row = [72 * x for x in (6, -1, -1, 6)]
    source = [286720 * x for x in (-2, 1, -1, 0)]
    value = sum(x * y for x, y in zip(row, source))
    assert value == -122880 * 4 * 2 * 3 * 4 * 3 * 7 == -247726080
    native = -square * value * Fraction(ratios[0], ratios[1] ** 2)
    assert native == 208042343792640
    print("published A Q1 on translated block:", value)
    print("published units, projected direct and iterated:", 0, -square * value)
    print("native units, projected direct and iterated:", 0, native)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--bps", type=Path)
    run(parser.parse_args().bps)
