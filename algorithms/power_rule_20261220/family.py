"""Classify a fixed deficit over Q[d] and test all exceptional integers."""

import argparse
import hashlib
from collections import defaultdict
from pathlib import Path
from flint import fmpq, fmpq_poly
from cores import cores, row, insert, specialize


def matrix(basis):
    result = []
    for v in basis.values():
        single = defaultdict(fmpq_poly)
        for (key, i), a in v.items():
            single[key][i] = fmpq(a.numerator, a.denominator)
        result.append(dict(single))
    return result


def rational_rank(basis, d, positive):
    reduced = {}
    for poly in basis.values():
        a = specialize(poly, d)
        if positive:
            a.pop((), None)
        insert(reduced, a)
    return len(reduced)


def generic(rows, positive):
    # Fraction-free row reduction. Every left operation is invertible
    # away from the roots of the explicitly recorded pivot and gcd list.
    excluded = set()
    factors = set()
    echelon = {}

    def avoid(x):
        assert x
        if x.degree() > 0:
            v = x.numer()
            tag = str(v)
            if tag not in factors:
                factors.add(tag)
                excluded.update(int(z) for z, k in v.roots() if z > 0)

    for r in rows:
        a = {k: v for k, v in r.items() if k or not positive}
        while a:
            j = min(a)
            if j not in echelon:
                avoid(a[j])
                echelon[j] = a
                break
            b = echelon[j]
            u, v = b[j], a[j]
            ans = {}
            common = None
            for k in sorted(a.keys() | b.keys()):
                if k == j:
                    continue
                z = a.get(k, 0) * u - b.get(k, 0) * v
                if z:
                    ans[k] = z
                    common = z if common is None else common.gcd(z)
            if ans:
                avoid(common)
                ans = {k: z // common for k, z in ans.items()}
            a = ans
    digest = hashlib.sha256(("\n".join(sorted(factors)) + "\n").encode()).hexdigest()
    print(
        "positive" if positive else "full",
        "rank",
        len(echelon),
        "pivot or gcd polynomials",
        len(factors),
        digest,
    )
    return len(echelon), excluded


def classify(c):
    basis = {}
    grades = []
    check = set()
    first = (c + 1) // 2
    upper = 2 * first - 1
    for r in range(first, upper):
        count = 0
        for core in cores(c, r):
            insert(basis, row(c, r, core))
            count += 1
        A = matrix(basis)
        print("deficit", c, "grade", r, "cores", count, "polynomial row basis", len(A))
        full, a = generic(A, False)
        pos, b = generic(A, True)
        assert 0 <= full - pos <= 1
        candidates = sorted(x for x in a | b if x + 2 * c >= 5)
        check.update(candidates)
        print("candidate exceptional parameters", candidates)
        hits = {}
        for d in candidates:
            f = rational_rank(basis, d, False)
            p = rational_rank(basis, d, True)
            assert f <= full and p <= pos and 0 <= f - p <= 1
            hits[d] = f > p
            print("tested", d, f, p)
        grades.append((r, full > pos, hits))
        if full > pos and all(hits.values()):
            break

    def order(d):
        return next((r for r, h, tests in grades if tests.get(d, h)), upper)

    generic_order = order(None)
    exc = {d: order(d) for d in sorted(check) if order(d) != generic_order}
    print("c", c, "generic order", generic_order, "all exceptions", exc)
    if c <= 4:
        assert generic_order == upper and not exc


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for name in ("family.py", "cores.py"):
        print(
            hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest(),
            name,
        )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("c", nargs="+", type=int)
    a = parser.parse_args()
    for c in a.c:
        if c <= 0:
            parser.error("positive c required")
        classify(c)


if __name__ == "__main__":
    main()
