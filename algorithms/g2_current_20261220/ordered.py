"""Check the ambiguity and current normalization by a second calculation.

Expand every bracket as an ordered commutator.  Quotient five-letter traces
only by cyclicity.  Polarize repeated jets by their own exterior variables.
"""

from collections import Counter
from itertools import product
from fractions import Fraction
from flint import fmpz_mat


def jet(n):
    p, q, *bits = n
    return p + q + sum(bits)


def parity(n):
    return (1 + sum(n[2:])) % 2


def decompose(n, length, low=()):
    if length == 1:
        if n >= low and jet(n):
            yield (n,)
        return
    for h in product(*(range(i + 1) for i in n)):
        if not jet(h) or h < low:
            continue
        rest = tuple(i - j for i, j in zip(n, h))
        for v in decompose(rest, length - 1, h):
            yield (h,) + v


def split(n):
    # Unordered split of one jet.  Move the two flavour monomials
    # to the left and compare to the sorted original flavour order.
    for x, y in decompose(n, 2):
        first = [i for i in range(3) if x[i + 2]]
        second = [i for i in range(3) if y[i + 2]]
        k = sum(i > j for i in first for j in second)
        k += len(first) * parity(y)
        yield x, y, Fraction((-1) ** k, 1 + (x == y))


def expand(t):
    if isinstance(t, int):
        yield (t,), 1
        return
    a, b = t
    for i, x in expand(a):
        for j, y in expand(b):
            yield i + j, x * y
            yield j + i, -x * y


def test(n):
    columns = []
    for x, y in decompose(n, 2):
        if not min(sum(x[:2]), sum(y[:2])):
            continue
        # Build Tr([X,x][Y,y]) and the second possible colour order.
        for switch in range(1 + (x != y)):
            values = Counter()
            for i, t in enumerate((x, y)):
                for a, b, f in split(t):
                    if i == 0:
                        out, factors = (a, b, y), [(0, 1), 2]
                    else:
                        out, factors = (x, a, b), [0, (1, 2)]
                        f *= (-1) ** parity(x)
                    h, k = factors[:: 1 - 2 * switch]
                    for u, v in expand((3, h)):
                        for w, z in expand((4, k)):
                            row = u + w
                            pivot = row.index(3)
                            order = (row[pivot:] + row[:pivot])[1:]
                            perm = [j for j in order if j != 4]
                            # The field coefficients retain their operator
                            # order even when the colour trace is rotated.
                            sign = sum(
                                parity(out[r]) * parity(out[s])
                                for r in range(3)
                                for s in range(r + 1, 3)
                                if perm.index(r) > perm.index(s)
                            )
                            idx = tuple(out[j] if j < 3 else "Y" for j in order)
                            values[idx] += (-1) ** sign * f * v * z
            columns.append(values)
    rows = set().union(*columns)
    entries = [[2 * c[h] for c in columns] for h in rows]
    assert all(x.denominator == 1 for row in entries for x in row)
    matrix = fmpz_mat([[int(x) for x in row] for row in entries])
    assert matrix.ncols() - matrix.rank() == int(not sum(n[2:]))
    return matrix.ncols(), matrix.rank()


def calibration():
    # Strip the colour Casimir, i and pi powers in the common convention.
    residue = 2 * 128 * Fraction(1, 64) ** 2 / 2
    ward = Fraction(1, 2) * Fraction(1, 4) * Fraction(2, 4)
    assert 2 * residue == ward
    assert ward / (-2) == -Fraction(1, 32)
    print("ordered point split, bilinear, pair", residue, ward, ward / (-2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    calibration()
    for nd, nf in ((2, 1), (2, 2), (3, 0), (3, 1), (4, 0)):
        result = []
        for q in range(nd + 1):
            trials = {
                test((nd - q, q, *n))
                for n in product(range(2), repeat=3)
                if sum(n) == nf
            }
            assert len(trials) == 1
            result.append(trials.pop())
        print("ordered traces", nd, nf, result)
