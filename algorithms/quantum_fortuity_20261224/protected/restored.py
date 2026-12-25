"""Neutrality under the restored continuous flavour rotations at h=0."""

from birth import cyclic
from bridge import bridge
from couplings import add
from leigh import space, trace_relations, multiply, derivative
from operators import column, curl, odd
from pencil import apply, split_at, charge
from traces18 import rank, integral


def neutral(k):
    # Scalar weights are +1 on their flavour, duals carry -1, gauge letters zero.
    n = [0] * 3
    for tr in k:
        for j, p, m in tr:
            if j < 6:
                n[j % 3] += 1 if j < 3 else -1
    return n[0] == n[1] == n[2]


def select(v, dotted):
    q = odd(v)
    if dotted:
        q = curl(q)
    return add(q.copy(), -1, cyclic(q)[1])


def subset(w, y, zero=True):
    d, p, m = w
    out = []
    for k in space((d, 0, p, m), y):
        if charge(k) == 0 and neutral(k) == zero:
            u = select({k: 1}, p * m)
            if u:
                out.append(u)
    if zero and y >= 5:
        for v in trace_relations((d, 0, p, m), y, 4):
            if neutral(next(iter(v))):
                assert not select(v, p * m)
    return out


def sector(w, zero=True):
    hist = []
    inc = []
    for y in range(2, sum(w) + 1):
        v = subset(w, y, zero)
        a = [integral(apply(f, split_at, 0)) for f in v]
        n = rank(v)
        assert rank(v + inc) == n
        hist.append(n - rank(inc) - rank(a))
        inc = a
    print(
        "At h=0 in the two nontrivial cyclic phases",
        "neutral" if zero else "charged",
        w,
        hist,
    )
    return hist


def run():
    assert sector((6, 0, 0)) == [0, 0, 0, 6, 0]
    assert sector((3, 1, 1)) == [0, 0, 2, 0]
    assert sector((3, 1, 0)) == [0, 0, 0]
    # Verify the surviving direction is independent of the current product
    # and the original scalar times level-eight product at the restored point.
    k, current, r, s, u, v, p, t = bridge()
    extra = multiply(column((1, "XX")), odd(column((1, "YZA"))))
    den = [integral(apply(a, split_at, 0)) for a in subset((6, 0, 0), 4)]
    result = [rank(den)]
    for z in (extra, r, u):
        assert all(neutral(g) for g in z)
        assert not apply(z, split_at, 0)
        den.extend(integral(a) for a in cyclic(select(z, False)))
        result.append(rank(den))
    assert result == [10, 12, 14, 16]
    print(
        "Neutral undotted ranks, incoming, ordinary products, current products, restored operators",
        result,
    )
    # The two remaining neutral dimensions are dotted products.
    w = (3, 1, 1)
    dots = [integral(apply(a, split_at, 0)) for a in subset(w, 3)]
    j = column((1, "YZ"))
    g = column((1, "XL+"))
    q = multiply(derivative(j, 2), g)
    assert not apply(q, split_at, 0)
    assert all(neutral(k) for k in q)
    assert rank(dots + list(map(integral, cyclic(select(q, True))))) == rank(dots) + 2
    print("Neutral dotted space exhausted by the two relative derivatives.")
    assert sector((6, 0, 0), False) == [0, 0, 0, 2, 2]
    assert sector((3, 1, 1), False) == [0, 0, 6, 0]
    assert sector((3, 1, 0), False) == [0, 0, 4]
    # At four colours the two charged bosons are identities.
    rel = [select(v, False) for v in trace_relations((6, 0, 0, 0), 6, 4)]
    inc = [integral(apply(a, split_at, 0)) for a in subset((6, 0, 0), 5, False)]
    assert [rank(rel), rank(inc), rank(inc + rel)] == [2, 8, 10]
    other = multiply(j, odd(column((1, "YZA"))))
    diff = multiply(derivative(column((1, "XX")), 2), g)
    for a in (other, diff):
        assert all(not neutral(k) for k in a)
        assert not apply(a, split_at, 0)
    den = [integral(apply(a, split_at, 0)) for a in subset((6, 0, 0), 4, False)]
    assert (
        rank(den) == 8
        and rank(den + list(map(integral, cyclic(select(other, False))))) == 10
    )
    den = [integral(apply(a, split_at, 0)) for a in subset(w, 3, False)]
    dr = [integral(curl(derivative(a, 2))) for a in subset((3, 1, 0), 4, False)]
    pr = list(map(integral, cyclic(select(diff, True))))
    assert [rank(a) for a in (den, den + dr, den + dr + pr)] == [2, 6, 8]
    print("Charged fermions exhausted by four translations and four products.")


if __name__ == "__main__":
    run()
