"""Direct three-input action at level 14 for the Leigh–Strassler potential."""

from collections import Counter
from fractions import Fraction
from functools import cache, partial
from itertools import permutations
from cayley import collect
from fermat import W, action, scaled, tree, combination
from leigh import space, ferm, trace_relations, matrix
from triangle import vertices, dual, one

endpoint = combination([(1, "XL+-L+-"), (-2, "XL--L++"), (-2, "XL++L--")])


def after(t, j):
    return t[t.index(j) + 1 :] + t[: t.index(j)]


@cache
def reduce_traces(t, n, s):
    """Contract s with -s and read the two odd outputs in order 5,6."""
    if s == 0:
        assert len(t) == 1 and sorted(t[0]) == [0, 5, 6]
        return 1 if after(t[0], 0) == (5, 6) else -1
    a = next(i for i, v in enumerate(t) if s in v)
    b = next(i for i, v in enumerate(t) if -s in v)
    c = tuple(v for i, v in enumerate(t) if i != a and i != b)
    r = after(t[a], s)
    if a == b:
        j = r.index(-s)
        v, w = r[:j], r[j + 1 :]
        z, p = (v, w), (v + w,)
    else:
        w = after(t[b], -s)
        z, p = (r + w,), (r, w)

    def evaluate(z):
        if any(len(v) == 1 for v in z):
            return 0
        return n ** z.count(()) * reduce_traces(c + tuple(v for v in z if v), n, s - 1)

    return evaluate(z) - Fraction(1, n) * evaluate(p)


def pairing(u):
    return 1 if u in (3, 4, 5, 6) else -1


@cache
def vertex_weights(i, j, k, q, h):
    # Trace the middle split against the middle colour. Enter by the
    # left derivative, leave by the right derivative. The end Jacobians
    # are -[U,T_1] and (-1)^|k| [T_3,V], with even matrix tests U,V.
    left, right = dual[i], dual[k]
    common = -((-1) ** ferm[k]) * pairing(i) * pairing(right)
    first, second = 0, 0
    for a, b, x, _ in vertices(j, q, h):
        if (a, b) == (left, right):
            second += common * x
        if (a, b) == (right, left):
            first += common * x * (-1) ** (ferm[a] * ferm[b])
    return first, second


def path(v, n, q, h):
    names = [x for t in v for x, a, b in t]
    assert len(names) == 4
    answer = 0
    for i, z in enumerate(names):
        # The spectator has one scalar slot and carries the whole discrete charge.
        if z != 0:
            continue
        active = [j for j in range(4) if j != i]
        order = [0 if j == i else active.index(j) + 1 for j in range(4)]
        it = iter(order)
        base = tuple(tuple(next(it) for r in t) for t in v)
        for j in permutations(active):
            a, b, c = [order[t] for t in j]
            first, second = vertex_weights(*(names[t] for t in j), q, h)
            sign = (-1) ** sum(
                m > t and ferm[names[m]] and ferm[names[t]]
                for p, m in enumerate(j)
                for t in j[p + 1 :]
            )
            for u, s1 in [((5, -a), 1), ((-a, 5), -1)]:
                for w, s2 in [((-c, 6), 1), ((6, -c), -1)]:
                    for d, s3 in [(u + (-b,) + w, first), (u + w + (-b,), second)]:
                        if s3:
                            answer += (
                                sign * s1 * s2 * s3 * reduce_traces(base + (d,), n, 3)
                            )
    # Each oriented path gives 4/12 on the (02,20) component. The
    # coefficient of that ordered trace in the invariant tensor is -2.
    return Fraction(-answer, 6)


def table(n, q, h):
    u = 0 if q is None else 1
    v = 0 if q is None else q
    d = n * n + 6
    rows = [
        (20 * n, "XX AF", "XA XF"),
        (2 * d, "XXAF", "XXFA", "XAXF"),
        (10 * n, "XY BF", "XZ CF", "XB YF", "XC ZF", "XF YB", "XF ZC"),
        (
            d,
            "XYBF",
            "XYFB",
            "XZCF",
            "XZFC",
            "XBYF",
            "XBFY",
            "XCZF",
            "XCFZ",
            "XFYB",
            "XFZC",
            "XFBY",
            "XFCZ",
        ),
        (-5 * n * (u + v), "XA BC", "XC AB"),
        (5 * n * (u + v), "XB AC"),
        ((n * n - 4) * h, "XAAA", "XBBB", "XCCC"),
        (-5 * u - (n * n + 1) * v, "XABC", "XBCA", "XCAB"),
        ((n * n + 1) * u + 5 * v, "XACB", "XBAC", "XCBA"),
    ]
    column = Counter()
    for k, *terms in rows:
        for x in terms:
            ((w, s),) = collect([(1, x)]).items()
            assert s == 1 and w not in column
            column[w] = Fraction(k, 3)
    return column


def main():
    src = space(W[0], 4)
    assert len(src) == 78
    for n in (3, 4, 5):
        variation = action(endpoint, n, tree)
        rows = space(W[2], 4)
        identities = trace_relations(W[2], 4, n)
        assert (
            matrix(rows, identities + [variation]).rank()
            == matrix(rows, identities).rank() + 1
        )
        for q, h in [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (None, 1)]:
            triangle = partial(one, q=q, h=h)
            formula = table(n, q, h)
            assert set(formula) <= set(src)
            for v in src:
                c = path(v, n, q, h)
                assert c == formula[v], (v, n, q, h, c, formula[v])
                assert action(triangle(v, n), n, triangle) == scaled(-c, variation)
        print(
            "Direct two-loop paths and squared triangle",
            n,
            len(src),
            "words, 6 points and pure cubes",
        )


if __name__ == "__main__":
    main()
