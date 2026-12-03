"""Gauge realization/root inputs only; no sector solver or cohomology answers.

G2 uses the exact seven-dimensional three-form stabilizer already used by
runtime/work/sp3-native.nosync/g2_full_classical_screen_v1.py in this repository.
All defining traces and Taylor-letter conventions are unchanged.
"""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm
from flint import fmpq_mat


def zero(n):
    return [[0 for _ in range(n)] for _ in range(n)]


def skew(n, i, j):
    a = zero(n)
    a[i][j], a[j][i] = 1, -1
    return a


def linear_combination(coefficients, matrices):
    n = len(matrices[0])
    return [[sum(c*a[i][j] for c, a in zip(coefficients, matrices))
             for j in range(n)] for i in range(n)]


def SU3():
    basis = []
    for i, j in permutations(range(3), 2):
        a = zero(3)
        a[i][j] = 1
        basis.append(a)
    for i in range(2):
        a = zero(3)
        a[i][i], a[2][2] = 1, -1
        basis.append(a)
    weights = ((1, 0), (0, 1), (0, 0))
    roots = [tuple(a[i]-b[i] for i in range(2)) for a in weights for b in weights if a != b]
    cartan = []
    for i in range(2):
        a = zero(3)
        for j in range(3):
            a[j][j] = Fraction(2 if j == i else -1, 3)
        cartan.append(a)
    return dict(name='SU3', basis=basis, cartan=cartan, roots=roots,
                rank=2, weyl_order=6, root_eigenvalues='real',
                defining_representation='traceless 3 by 3 matrices', construction_checks={})


def SO7():
    basis = [skew(7, i, j) for i, j in combinations(range(7), 2)]
    roots = []
    for i in range(3):
        for sign in (-1, 1):
            v = [0]*3
            v[i] = sign
            roots.append(tuple(v))
    for i, j in combinations(range(3), 2):
        for a, b in product((-1, 1), repeat=2):
            v = [0]*3
            v[i], v[j] = a, b
            roots.append(tuple(v))
    return dict(name='SO7', basis=basis,
                cartan=[skew(7, 1, 2), skew(7, 3, 4), skew(7, 5, 6)],
                roots=roots, rank=3, weyl_order=48, root_eigenvalues='imaginary',
                defining_representation='antisymmetric 7 by 7 matrices', construction_checks={})


def G2():
    phi = {}
    for triple, coefficient in (((0,1,2),1), ((0,3,4),1), ((0,5,6),1),
                                ((1,3,5),1), ((1,4,6),-1), ((2,3,6),-1), ((2,4,5),-1)):
        for order in permutations(range(3)):
            sign = (-1)**sum(order[i] > order[j] for i in range(3) for j in range(i+1,3))
            phi[tuple(triple[i] for i in order)] = coefficient*sign
    ambient = [skew(7, i, j) for i, j in combinations(range(7), 2)]
    equations = []
    for i, j, k in combinations(range(7), 3):
        equations.append([sum(a[t][i]*phi.get((t,j,k),0)+a[t][j]*phi.get((i,t,k),0)
                              +a[t][k]*phi.get((i,j,t),0) for t in range(7)) for a in ambient])
    reduced, rank = fmpq_mat(equations).rref()
    pivots = [next(j for j in range(21) if reduced[i,j]) for i in range(rank)]
    basis = []
    for j in range(21):
        if j in pivots:
            continue
        row = [Fraction(0)]*21
        row[j] = Fraction(1)
        for i, pivot in enumerate(pivots):
            row[pivot] = -Fraction(str(reduced[i,j]))
        denominator = lcm(*(x.denominator for x in row))
        basis.append(linear_combination([int(x*denominator) for x in row], ambient))
    for a in basis:
        assert all(sum(a[t][i]*phi.get((t,j,k),0)+a[t][j]*phi.get((i,t,k),0)
                       +a[t][k]*phi.get((i,j,t),0) for t in range(7)) == 0
                   for i, j, k in product(range(7), repeat=3))
    positive = ((1,0),(0,1),(1,1),(2,1),(1,-1),(1,2))
    roots = [v for root in positive for v in (root, tuple(-x for x in root))]
    a, b, c = skew(7,1,2), skew(7,3,4), skew(7,5,6)
    return dict(name='G2', basis=basis, cartan=[linear_combination([1,-1],[a,c]),
                                               linear_combination([1,-1],[b,c])],
                roots=roots, rank=2, weyl_order=12, root_eigenvalues='imaginary',
                defining_representation='stabilizer of the pinned octonionic 3-form in so(7)',
                construction_checks={'stabilizer_constraint_rank':rank,
                                     'full_three_form_component_checks':len(basis)*7**3})


INPUTS = {'SU3': SU3, 'SO7': SO7, 'G2': G2}
