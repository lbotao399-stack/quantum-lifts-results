"""Four independent universal rows annihilating all ten-mark restrictions."""

from collections import Counter
import gzip
from math import prod
from certificate import HERE, SOURCE, vector, P
from transfer import onhook
import section as S


def read():
    with gzip.open(HERE / "series.txt.gz", "rt", encoding="ascii") as f:
        for j in range(4):
            a, m, s = f.readline().split()
            assert a == "H" and s == "1"
            H = vector(f, m)
            b, n, d = f.readline().split()
            assert b == "V" and int(d) > 0
            V = vector(f, n)
            yield H, V, int(d)
        assert not f.read()


def validate(H, V):
    sym = Counter()
    for w, c in H.items():
        assert all(h == "L" for h, i, u in w[:-2])
        assert w[-2][0] == "R" and w[-1][0] == "T"
        sym[w[:-2] + (tuple(sorted(w[-2][2] + w[-1][2])),)] += c
    assert not S.clean(sym)
    S.inspect(H, SOURCE, 0, 0, True)
    assert all(not S.gen(H, ((i + 1, i, False, 1),)) for i in range(4))
    if V:
        S.inspect(V, SOURCE, 10, 0)


def independent(H, basis):
    # A residue-field minor suffices for independence. All series
    # and all cut equalities below are computed over the rationals.
    q = {w: c % P for w, c in H.items() if c % P}
    while q:
        x = min(q)
        if x not in basis:
            u = pow(q[x], -1, P)
            basis[x] = {w: u * c % P for w, c in q.items()}
            return
        q = S.clean({w: c % P for w, c in S.combine([q, basis[x]], [1, -q[x]]).items()})
    raise ValueError("dependent row")


SCALE = 2**5 * 3**3 * 5 * 7


def gamma(f):
    if len(f) == 2:
        r, t = f
        return S.diff(onhook(t[2], r[2][0]), (), "r")
    w = {(f,): 1}
    return S.combine(
        [S.diff(S.diff(w, (), a), (), b) for a, b in (("r", "d"), ("d", "r"))], [1, 1]
    )


def series(H):
    # Intern factors. A negative index is the unique unsplit hook.
    # At most one B occurs, so reordering carries no sign.
    numbers = {}
    factors = {}
    rules = {}

    def number(f):
        if f not in numbers:
            i = len(numbers) + 1
            if len(f) == 2:
                i = -i
            numbers[f] = i
            factors[i] = f
        return numbers[f]

    def encode(w):
        return tuple(sorted(map(number, w)))

    v = {encode(w[:-2] + (w[-2:],)): c for w, c in H.items()}
    assert len(v) == len(H)
    for n in range(1, 11):
        out = {}
        for w, c in v.items():
            for i, f in enumerate(w):
                if f not in rules:
                    a = gamma(factors[f])
                    assert all((SCALE * x).denominator == 1 for x in a.values())
                    rules[f] = [(encode(u), int(SCALE * x)) for u, x in a.items()]
                if not rules[f]:
                    continue
                y = w[:i] + w[i + 1 :]
                r = c * (n + int(w[0] < 0 and f > 0))
                for a, x in rules[f]:
                    z = tuple(sorted(y + a))
                    out[z] = out.get(z, 0) + r * x
        v.clear()
        for w, c in out.items():
            if c:
                v[w] = c
        out.clear()
    assert all(w[0] > 0 for w in v)
    return {tuple(sorted(factors[j] for j in w)): c for w, c in v.items()}


def verify():
    basis = {}
    multiplier = prod(2 * n * (n + 1) * SCALE for n in range(1, 11))
    for j, (H, V, d) in enumerate(read()):
        validate(H, V)
        independent(H, basis)
        z = series(H)
        assert not S.combine([z, S.cut(V, SOURCE, 11)], [d, -multiplier])
        print(
            "row",
            j + 1,
            "terms",
            len(H),
            "ten marks",
            len(z),
            "preimage",
            len(V),
            "denominator",
            d,
            "residual",
            0,
            flush=True,
        )
    assert len(basis) == 4
    print("independent universal rows", len(basis))


if __name__ == "__main__":
    verify()
