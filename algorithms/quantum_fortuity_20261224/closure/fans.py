"""Polarise the colour matrix power and compare against labelled paths."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, prod

from cartesian import MASKS, PHASES, clean, dressed, eps, lin, sign, source
from detector import double_ghost, incidence


@cache
def matrix(counts):
    """Sum of J_1 ... J_n on all labelled permutations, J_a(i,j)=epsilon(a,i,j)."""
    if not any(counts):
        return {(i, i): 1 for i in range(3)}
    out = Counter()
    for a, d in enumerate(counts):
        if d == 0:
            continue
        sub = list(counts)
        sub[a] -= 1
        for (b, e), v in matrix(tuple(sub)).items():
            if a == b:
                continue
            i = 3 - a - b
            out[i, e] += d * eps(a, i, b) * v
    return clean(out)


@cache
def exterior(species):
    """Ordered complementary slots in the Cartesian variables."""
    # b,psi_i,phi_i give 1, theta_i, -theta_j theta_k in cyclic order.
    miss = ((1, 2), (2, 0), (0, 1), (), (0,), (1,), (2,))
    slots = tuple(i for j in species for i in miss[j])
    if len(set(slots)) != len(slots):
        return 0, 0
    rest = 7 - sum(1 << i for i in slots)
    tail = tuple(i for i in range(3) if rest >> i & 1)
    val = sign(tail + slots) * (-1) ** (
        sum(i < 3 for i in species) + len(tail) * (1 + len(slots))
    )
    return rest, val


@cache
def polar(used):
    """First endpoint empty, pure plus and pure minus jets, common path scalar omitted."""
    counts = tuple(sum(int(x % 3 == i) for x in used) for i in range(3))
    h, t = exterior(tuple(i // 3 for i in used))
    return {
        (h, i, j): -2 * v * t for (i, j), v in matrix(counts).items() if i <= j and t
    }


@cache
def choices(seq, order):
    # No non-b species can occur twice. All b's are dealt with by multiplicities.
    kinds = [i for i in range(7) if i != 3 and i in seq]
    arr = []
    for n in range(4):
        count = order + 1 - n
        if seq.count(3) < count:
            continue
        for p in combinations(kinds, n):
            if exterior(tuple(sorted(p + (3,) * count)))[1]:
                arr.append((p, count))
    return arr


@cache
def act(w, order, project):
    out = Counter()
    seq = tuple(x // 3 for x in w)
    if seq.count(3) < order - 2:
        return {}
    if project and sum(x in (0, 1) for x in w) > 1:
        return {}
    fs = [w.count(9 + i) for i in range(3)]
    for p, n in choices(seq, order):
        for z in product(*(sorted(set(x for x in w if x // 3 == d)) for d in p)):
            nw = list(w)
            for x in z:
                nw.remove(x)
            if project and (0 in nw or 1 in nw):
                continue
            rep = sign(tuple(x for x in z + tuple(nw) if x >= 12)) * prod(
                w.count(x) for x in z
            )
            for a in range(max(0, n - fs[1] - fs[2]), min(fs[0], n) + 1):
                for b in range(max(0, n - a - fs[2]), min(fs[1], n - a) + 1):
                    numbers = (a, b, n - a - b)
                    used = tuple(
                        sorted(
                            z
                            + tuple(
                                9 + i for i, k in enumerate(numbers) for _ in range(k)
                            )
                        )
                    )
                    rem = (
                        tuple(x for x in nw if x < 9)
                        + tuple(
                            9 + i
                            for i, k in enumerate(numbers)
                            for _ in range(fs[i] - k)
                        )
                        + tuple(x for x in nw if x >= 12)
                    )
                    fac = rep * prod(comb(o, k) for o, k in zip(fs, numbers))
                    for key, v in polar(used).items():
                        out[key + (rem,)] += v * fac
    return clean(out)


def action(pol, order, project=True):
    return lin(pol, lambda w: act(w, order, project))


def paths(used):
    """Independent check by ordered edges before symmetrising."""
    r = len(used) - 1
    ans = Counter()
    for p in permutations(used):
        s = sign(tuple(x for x in p if x >= 12)) * prod(PHASES[x // 3] for x in p)
        out = incidence(tuple(MASKS[z // 3] for z in p))
        if not out:
            continue
        for edges in product(range(3), repeat=r):
            col = s * prod(
                eps(x % 3, i, j) for x, i, j in zip(p[1:-1], edges, edges[1:])
            )
            if not col:
                continue
            for i, j in product(range(3), repeat=2):
                v = col * eps(p[0] % 3, edges[0], i) * eps(p[-1] % 3, edges[-1], j)
                if not v:
                    continue
                for (h, k), a in out.items():
                    if h == 0 and i <= j:
                        ans[k, i, j] += a * v
                    if k == 0 and j <= i:
                        ans[h, j, i] += a * v * (-1) ** (r + 1 + h.bit_count())
    return clean(ans)


def check():
    totals = []
    for order in (1, 2):
        count = 0
        for w in combinations_with_replacement(range(21), order + 1):
            if len(set(z for z in w if z >= 12)) != sum(z >= 12 for z in w):
                continue
            assert paths(w) == polar(w)
            if order == 2:
                assert {(i, j): -v for (h, i, j), v in polar(w).items() if not h} == {
                    (i, j): v for (i, j), v in double_ghost(w).items() if i <= j
                }
            count += 1
        totals.append(count)
    # Verify the complementary-slot rule at every degree needed for the finite proofs.
    # For higher orders choose each omitted position directly rather than 2^(3r) expansions.
    cases = 0
    for r in range(1, 8):
        for n in range(min(r + 1, 3) + 1):
            for p in permutations((0, 1, 2, 4, 5, 6), n):
                for where in combinations(range(r + 1), n):
                    z = [3] * (r + 1)
                    for j, x in zip(where, p):
                        z[j] = x
                    masks = [MASKS[x] for x in z]
                    omitted = [
                        [j for j, h in enumerate(masks) if not (h >> i & 1)]
                        for i in range(3)
                    ]
                    h, v = exterior(tuple(z))
                    if max(map(len, omitted)) > 1:
                        assert not v
                        continue
                    # First endpoint has empty flavour. Every surplus goes to the last.
                    skip = [x[0] if x else r for x in omitted]
                    slots = [
                        (j + int(j >= skip[i]), i) for j in range(r) for i in range(3)
                    ]
                    tail = [(r, i) for i, x in enumerate(omitted) if not x]
                    assert sum(1 << i for _, i in tail) == h
                    powers = sum(x.bit_count() for x in masks) + sum(
                        (1 + x.bit_count()) * y.bit_count()
                        for j, x in enumerate(masks)
                        for y in masks[j + 1 :]
                    )
                    test = sign(slots + tail) * (-1) ** (
                        powers + sum(r - j for j in skip) + len(tail)
                    )
                    assert v == test * prod(PHASES[x] for x in z)
                    cases += 1
    print(
        "Ordered Cartesian pairs, triples and nonzero exterior assignments through order seven",
        *totals,
        cases,
    )
    primary, _, _ = source()
    for m in range(7):
        r = m + 2
        u = dressed(primary, m, False)
        j = int(r % 2 == 0)
        raw = action(u, r)[0, 0, j, (2,) * (m + 2) + (12, 13)]
        pref = (-1) ** (r + 1) * 2**r
        assert raw * pref == 80 * (-1) ** ((r + 1) // 2) * 2**m * 2 * factorial(r + 1)
    print("Checked the ordinary leading coefficient at orders 2 through 8.")


if __name__ == "__main__":
    check()
