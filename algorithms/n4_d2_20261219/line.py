"""Exact coefficients of the two-input reverse Taylor operator.

Input jets are (n_plus,n_minus,theta) in divided Taylor coordinates.
The selected shear lowers the plus degree and inserts theta index 1.
The returned coefficient multiplies the bracket with raised input colours.
"""
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import factorial


def exterior(sequence):
    """Reorder a list of distinct odd variables to increasing order."""
    if len(set(sequence)) != len(sequence):
        return 0
    return (-1) ** sum(i > j for k, i in enumerate(sequence) for j in sequence[k+1:])


@cache
def flavour(s, t):
    # Expand (theta_0-theta'_0)(theta_2-theta'_2) on the interpolated output.
    out = tuple(i for i in range(3) if (i in s)+(i in t)-(i != 1))
    if any((i in s)+(i in t)-(i != 1) not in (0, 1) for i in range(3)):
        return 0
    lhs = (-1) ** (len(s)+len(t)+(len(s)+1)*len(t))
    target = list(s)+[3+i for i in t]
    # Only the chosen flavour needs interpolation. The other two are
    # identified across the diagonal by the two odd differences.
    residual = [3+i if i == 1 and i in t else i for i in out]
    total = 0
    for i,j in product((0,1), repeat=2):
        row = [3*i, 2+3*j] + residual
        if sorted(row) == target:
            total += (-1)**(i+j)*exterior(row)
    return lhs*total


def pair(x, y):
    a,b,s = x
    i,j,t = y
    sign = flavour(s, t)
    if not sign:
        return Fraction(0)
    r = a+b+(1 in s)
    u = i+j+(1 in t)
    return Fraction(2*sign*factorial(a+i)*factorial(b+j+1)*factorial(r)*factorial(u),
                    factorial(a)*factorial(b)*factorial(i)*factorial(j)*factorial(r+u+1))


def coefficients(cap):
    """Complete nonzero rows, including the missing constant-ghost terms."""
    vacuum = (0, 0, ())
    jets = [(i, n-k-i, s) for n in range(1,cap+1)
            for k in range(min(3,n)+1) for s in combinations(range(3), k)
            for i in range(n-k+1)]
    deg = [a+b+len(s) for a,b,s in jets]
    out = {}
    for i, x in enumerate(jets):
        if v := -pair(vacuum, x):
            out['gauge', x] = v
        for j, y in enumerate(jets):
            if deg[i]+deg[j] > cap:
                break
            if x <= y and (v := pair(x, y)):
                out['pair', x, y] = v
    return out
