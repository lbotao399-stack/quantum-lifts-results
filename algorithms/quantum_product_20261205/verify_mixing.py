#!/usr/bin/env python3
"""Exact native mixing directions and free Wick forms for four product targets.

This does not compute a renormalized physical product coefficient.  The two
independent scalar norm calculations are a complete Wick-graph sum and a
literal determinant-square monomial expansion.  No native rank is imported.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial
from pathlib import Path
import argparse
import hashlib
import json
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def clean(a):
    return {m: c for m, c in a.items() if c}


def parity(p):
    return (-1) ** sum(p[i] > p[j] for i in range(len(p))
                       for j in range(i + 1, len(p)))


def add(a, b, scale=1):
    out = Counter(a)
    for m, c in b.items():
        out[m] += scale * c
    return clean(out)


def mul(a, b):
    out = Counter()
    for m, c in a.items():
        for n, d in b.items():
            out[tuple(sorted(m + n))] += c * d
    return clean(out)


def determinant(matrix):
    out = {}
    for sigma in permutations(range(len(matrix))):
        term = {(): parity(sigma)}
        for i, j in enumerate(sigma):
            term = mul(term, matrix[i][j])
        out = add(out, term)
    return out


def scalar_cartan(rank):
    # J_a = E_(2a,2a+1) - E_(2a+1,2a); Tr(J_a J_b)=-2 delta_ab.
    gram = [[{tuple(sorted((i * rank + a, j * rank + a))): -2
              for a in range(rank)} for j in range(3)] for i in range(3)]
    direct = determinant(gram)
    minors = {}
    for axes in combinations(range(rank), 3):
        matrix = [[{(i * rank + a,): 1} for a in axes] for i in range(3)]
        minor = determinant(matrix)
        minors = add(minors, mul(minor, minor), -8)
    assert direct == minors, "Cauchy--Binet comparison failed"
    return direct


def flavour_action(poly, rank, source, target):
    out = Counter()
    for monomial, coefficient in poly.items():
        for slot, value in enumerate(monomial):
            species, colour = divmod(value, rank)
            if species == source:
                new = list(monomial)
                new[slot] = target * rank + colour
                out[tuple(sorted(new))] += coefficient
    return clean(out)


def exterior_multiply(a, b):
    out = Counter()
    for m, c in a.items():
        for n, d in b.items():
            if set(m) & set(n):
                continue
            sign = (-1) ** sum(i > j for i in m for j in n)
            out[tuple(sorted(m + n))] += c * d * sign
    return clean(out)


def glueball_cartan(rank, power):
    scalar = {(2 * a, 2 * a + 1): -2 for a in range(rank)}
    out = {(): 1}
    for _ in range(power):
        out = exterior_multiply(out, scalar)
    return out


def spin_action(poly, source, target):
    out = Counter()
    for monomial, coefficient in poly.items():
        for slot, value in enumerate(monomial):
            if value % 2 == source:
                new = list(monomial)
                new[slot] = value - source + target
                if len(set(new)) != len(new):
                    continue
                out[tuple(sorted(new))] += coefficient * parity(new)
    return clean(out)


def scalar_wick_graph_polynomial():
    """All 6*6*2^3 bosonic Wick matchings, each as a closed colour loop."""
    result = Counter()
    records = []
    for sigma in permutations(range(3)):
        for tau in permutations(range(3)):
            a = [[] for _ in range(3)]
            b = [[] for _ in range(3)]
            for i in range(3):
                a[i].append(i)
                a[sigma[i]].append(i)
                b[i].append(3 + i)
                b[tau[i]].append(3 + i)
            assert all(len(x) == 2 for x in a + b)
            for swaps in product((0, 1), repeat=3):
                parent = list(range(6))

                def find(i):
                    while parent[i] != i:
                        i = parent[i]
                    return i

                def union(i, j):
                    parent[find(i)] = find(j)

                for species in range(3):
                    for occurrence in range(2):
                        union(a[species][occurrence],
                              b[species][occurrence ^ swaps[species]])
                loops = len({find(i) for i in range(6)})
                sign = parity(sigma) * parity(tau)
                result[loops] += sign
                records.append([list(sigma), list(tau), list(swaps), loops, sign])
    assert len(records) == 288
    return clean(result), records


def independent_det_square_norm():
    """Nine independent scalar variables: expand (det X)^2 literally."""
    matrix = [[{(3 * i + j,): 1} for j in range(3)] for i in range(3)]
    det = determinant(matrix)
    square = mul(det, det)
    norm = 0
    rows = []
    for monomial, coefficient in sorted(square.items()):
        multiplicity = 1
        for count in Counter(monomial).values():
            multiplicity *= factorial(count)
        contribution = coefficient * coefficient * multiplicity
        norm += contribution
        rows.append([list(monomial), coefficient, multiplicity, contribution])
    assert len(det) == 6 and len(square) == 21 and norm == 144
    return norm, rows


def fermion_wick_polynomial(power):
    """Both fermion-species Wick permutations, including both signs."""
    total = Counter()
    records = []
    for sigma in permutations(range(power)):
        inverse = {sigma[i]: i for i in range(power)}
        for tau in permutations(range(power)):
            composition = [inverse[tau[i]] for i in range(power)]
            unseen = set(range(power))
            cycles = 0
            while unseen:
                cycles += 1
                i = next(iter(unseen))
                while i in unseen:
                    unseen.remove(i)
                    i = composition[i]
            sign = parity(sigma) * parity(tau)
            total[cycles] += sign
            records.append([list(sigma), list(tau), cycles, sign])
    assert len(records) == factorial(power) ** 2
    return clean(total), records


def evaluate(poly, dimension):
    return sum(c * dimension ** degree for degree, c in poly.items())


def charge_check(power):
    # Existing dotted-first native sector for S^(p-2) det(Tr gamma gamma).
    a = b = power - 2
    theta = 6
    length = 2 * power + 2
    energy = Fraction(theta + length, 2) + a + b
    left = Fraction(theta - length + a + b, 2)
    right = Fraction(a - b, 2)
    charges = [2 - Fraction(theta - length, 2)] * 3
    assert energy == 3 * power and left == right == 0
    assert charges == [power] * 3
    return {'native_weight': [a, b, 2, 2, 2], 'length': length,
            'E': int(energy), 'R': list(map(int, charges)), 'J_L': 0,
            'J_R': 0, 'j': 6 * power}


def main(output):
    registration = json.loads((HERE / 'REGISTER.json').read_text())
    for path, expected in registration['pins'].items():
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected, path
    start_cpu = time.process_time_ns()
    start_wall = time.monotonic_ns()
    scalar_poly, scalar_graphs = scalar_wick_graph_polynomial()
    assert scalar_poly == {3: 24, 2: -72, 1: 48}
    det_norm, det_rows = independent_det_square_norm()
    rows = []
    fermion_data = {}
    cartan_data = {}
    for N, power in [(7, 4), (8, 5), (9, 5), (9, 6)]:
        rank = N // 2
        dim_g = N * (N - 1) // 2
        cartan_scalar = scalar_cartan(rank)
        cartan_fermion = glueball_cartan(rank, power - 2)
        assert not glueball_cartan(rank, power), 'Original target should be Cartan invisible'
        for source, target in [(1, 0), (2, 1), (0, 1), (1, 2)]:
            assert not flavour_action(cartan_scalar, rank, source, target)
        assert not spin_action(cartan_fermion, 1, 0)
        assert not spin_action(cartan_fermion, 0, 1)
        chosen_scalar = tuple(sorted((0, 0, rank + 1, rank + 1,
                                      2 * rank + 2, 2 * rank + 2)))
        chosen_fermion = tuple(range(2 * (power - 2)))
        selected = cartan_scalar[chosen_scalar] * cartan_fermion[chosen_fermion]
        expected = (-2) ** (power + 1) * factorial(power - 2)
        assert selected == expected and selected != 0
        fermion_poly, fermion_graphs = fermion_wick_polynomial(power - 2)
        scalar_norm = evaluate(scalar_poly, dim_g)
        fermion_norm = evaluate(fermion_poly, dim_g)
        assert scalar_norm == det_norm * comb(dim_g, 3)
        assert fermion_norm == factorial(power - 2) ** 2 * comb(dim_g, power - 2)
        row = {'N': N, 'p': power, 'rank': rank, 'adjoint_dimension': dim_g,
               **charge_check(power), 'selected_Cartan_coefficient': selected,
               'scalar_Cartan_terms': len(cartan_scalar),
               'fermion_Cartan_terms': len(cartan_fermion),
               'full_Cartan_terms': len(cartan_scalar) * len(cartan_fermion),
               'scalar_Gram_free_norm': scalar_norm,
               'S_power_minus_two_free_norm': fermion_norm,
               'mixing_operator_free_norm': scalar_norm * fermion_norm,
               'free_cross_pairing_with_S_power': 0,
               'free_cross_pairing_reason': 'Different scalar and fermion occupations.'}
        rows.append(row)
        fermion_data[str(power - 2)] = {'polynomial': fermion_poly,
                                      'Wick_graphs': fermion_graphs}
        cartan_data[f'SO{N}_p{power}'] = {
            'scalar_variables': 'index = (I-1)*rank + a, I=1,2,3; a=0,...,rank-1',
            'fermion_variables': '2*a=plus, 2*a+1=minus, in interleaved Grassmann order',
            'scalar_terms': [[list(m), c] for m, c in sorted(cartan_scalar.items())],
            'fermion_terms': [[list(m), c] for m, c in sorted(cartan_fermion.items())],
            'complete_product_terms': [[list(m), list(n), c * d]
                for m, c in sorted(cartan_scalar.items())
                for n, d in sorted(cartan_fermion.items())],
            'selected_scalar_monomial': list(chosen_scalar),
            'selected_fermion_monomial': list(chosen_fermion)}
    result = {'schema': 'physical-product-mixing-exact-result-v1',
              'status': 'verified_native_mixing_and_free_Wick_form',
              'renormalized_physical_product_coefficient_computed': False,
              'all_order_physical_product_bridge_proved': False,
              'score_change': 0,
              'registration_sha256': hashlib.sha256((HERE / 'REGISTER.json').read_bytes()).hexdigest(),
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'scalar_Wick_graph_count': len(scalar_graphs),
              'scalar_Wick_loop_polynomial': scalar_poly,
              'independent_3_by_3_det_square_monomial_count': len(det_rows),
              'independent_3_by_3_det_square_norm': det_norm,
              'rows': rows,
              'scalar_Wick_graphs': scalar_graphs,
              'independent_det_square_terms': det_rows,
              'fermion_Wick_certificates': fermion_data,
              'full_Cartan_certificates': cartan_data,
              'cpu_nanoseconds': time.process_time_ns() - start_cpu,
              'wall_nanoseconds': time.monotonic_ns() - start_wall,
              'max_RSS_KiB': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'rows', 'cpu_nanoseconds',
                                                  'wall_nanoseconds', 'max_RSS_KiB')}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE / 'RESULT.json')
    args = parser.parse_args()
    main(args.output)
