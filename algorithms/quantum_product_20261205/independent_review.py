#!/usr/bin/env python3
"""Independent full-colour oscillator-polynomial review; no producer imports."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import resource
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def scalar_polynomial(dimension, trace_coefficient=1):
    # Use the five explicit Gram-determinant terms, expand every actual
    # colour index, and collect occupation monomials. No Wick graph loop
    # count, three-by-three minor decomposition, or binomial norm formula.
    terms = (
        (1, ((0, 0), (1, 1), (2, 2))),
        (2, ((0, 1), (1, 2), (0, 2))),
        (-1, ((0, 0), (1, 2), (1, 2))),
        (-1, ((1, 1), (0, 2), (0, 2))),
        (-1, ((2, 2), (0, 1), (0, 1))),
    )
    polynomial = Counter()
    for coefficient, pairs in terms:
        coefficient *= trace_coefficient ** 3
        for a in range(dimension):
            for b in range(dimension):
                for c in range(dimension):
                    indices = []
                    for colour, (left, right) in zip((a, b, c), pairs):
                        indices.extend((left * dimension + colour, right * dimension + colour))
                    polynomial[tuple(sorted(indices))] += coefficient
    return {monomial: coefficient for monomial, coefficient in polynomial.items() if coefficient}


def scalar_norm(polynomial):
    answer = 0
    contributions = Counter()
    for monomial, coefficient in polynomial.items():
        counts = Counter(monomial)
        # Each scalar flavour occurs twice; any individual occupation is0,1,2.
        assert all(count <= 2 for count in counts.values())
        factorial_weight = 2 ** sum(count == 2 for count in counts.values())
        contribution = coefficient * coefficient * factorial_weight
        answer += contribution
        contributions[factorial_weight] += contribution
    return answer, dict(sorted(contributions.items()))


def exterior_power(dimension, power, trace_coefficient=1):
    # Direct bitmask exterior multiplication, retaining every sign and all
    # coefficients; do not start from a subset/factorial norm formula.
    polynomial = {0: 1}
    for _ in range(power):
        following = Counter()
        for mask, coefficient in polynomial.items():
            for colour in range(dimension):
                first, second = 2 * colour, 2 * colour + 1
                inserted = (1 << first) | (1 << second)
                if mask & inserted:
                    continue
                swaps = (mask >> (first + 1)).bit_count() + (mask >> (second + 1)).bit_count()
                following[mask | inserted] += coefficient * trace_coefficient * (-1) ** swaps
        polynomial = {mask: value for mask, value in following.items() if value}
    return polynomial


def occupation_hash(polynomial):
    result = hashlib.sha256()
    for monomial, coefficient in sorted(polynomial.items()):
        result.update((repr(monomial) + ':' + str(coefficient) + '\n').encode())
    return result.hexdigest()


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (30, 30))
    resource.setrlimit(resource.RLIMIT_AS, (512 * 1024**2, 512 * 1024**2))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    manifest = json.loads((HERE / 'MANIFEST.json').read_text())
    pins = {}
    for row in manifest['files']:
        path = HERE / row['path']
        observed = hashlib.sha256(path.read_bytes()).hexdigest()
        assert observed == row['sha256'], row['path']
        pins[row['path']] = observed
    registration = json.loads((HERE / 'REGISTER.json').read_text())
    for path, expected in registration['pins'].items():
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected, path
    source = json.loads((HERE / 'RESULT.json').read_text())
    scalar_records = {}
    for dimension in (21, 28, 36):
        polynomial = scalar_polynomial(dimension)
        norm, contributions = scalar_norm(polynomial)
        scalar_records[str(dimension)] = dict(expanded_colour_triples_per_Gram_term=dimension ** 3,
            explicit_Gram_terms=5, collected_monomials=len(polynomial),
            occupation_polynomial_sha256=occupation_hash(polynomial),
            occupation_factorial_contributions=contributions, norm=norm)
        del polynomial
    rows = []
    for entry in source['rows']:
        dimension, power, rank = entry['adjoint_dimension'], entry['p'], entry['rank']
        fermions = exterior_power(dimension, power - 2)
        fermion_norm = sum(coefficient * coefficient for coefficient in fermions.values())
        scalar = scalar_records[str(dimension)]['norm']
        assert scalar == entry['scalar_Gram_free_norm']
        assert fermion_norm == entry['S_power_minus_two_free_norm']
        assert scalar * fermion_norm == entry['mixing_operator_free_norm']

        # Independently reconstruct the complete actual Cartan polynomial,
        # with original Tr(J_a J_b)=-2 delta_ab and interleaved odd order.
        cartan_scalar = scalar_polynomial(rank, -2)
        cartan_fermions = exterior_power(rank, power - 2, -2)
        old = source['full_Cartan_certificates'][f"SO{entry['N']}_p{power}"]
        assert cartan_scalar == {tuple(m): c for m, c in old['scalar_terms']}
        expected_fermions = {sum(1 << k for k in monomial): value for monomial, value in old['fermion_terms']}
        assert cartan_fermions == expected_fermions
        rebuilt = {(monomial, mask): coefficient * value for monomial, coefficient in cartan_scalar.items() for mask, value in cartan_fermions.items()}
        expected = {(tuple(m), sum(1 << k for k in n)): value for m, n, value in old['complete_product_terms']}
        assert rebuilt == expected
        assert not exterior_power(rank, power, -2)
        selected = (tuple(old['selected_scalar_monomial']), sum(1 << k for k in old['selected_fermion_monomial']))
        assert rebuilt[selected] == entry['selected_Cartan_coefficient']

        # Direct letter charges: six scalars and 2p-4 highest-weight gauginos.
        assert 6 + 3 * (2 * power - 4) // 2 == 3 * power
        assert 2 + (2 * power - 4) // 2 == power
        rows.append(dict(N=entry['N'], p=power, scalar_norm=scalar, fermion_norm=fermion_norm,
            full_raw_free_norm=scalar * fermion_norm, fermion_occupation_terms=len(fermions),
            fermion_coefficients=sorted(set(fermions.values())),
            fermion_polynomial_sha256=occupation_hash(fermions),
            complete_Cartan_terms_matched=len(rebuilt), selected_Cartan_coefficient=rebuilt[selected],
            original_S_power_Cartan_zero=True, charges=dict(E=3*power,R=[power]*3,J_L=0,J_R=0,j=6*power)))
    report = dict(schema='independent-full-colour-physical-product-mixing-review-v1', passed=True,
        source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), authenticated_packet_files=pins,
        scalar_full_colour_polynomials=scalar_records, rows=rows,
        producer_functions_imported=False,
        method='Expand every full-colour occupation monomial from the five literal Gram terms, and every fermion exterior-power coefficient by bitmask multiplication; compare all complete Cartan terms independently.',
        claim_scope='Formal native class under the existing adopted hypotheses, with raw canonical free physical Wick norm. No interacting physically protected/harmonic class or fixed-MS product-conversion coefficient is certified.',
        resources=dict(CPU_ns=time.process_time_ns()-cpu,wall_ns=time.monotonic_ns()-wall,peak_RSS_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024), score_change=0)
    (HERE / 'INDEPENDENT_REVIEW.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print(json.dumps(dict(passed=True,scalar_polynomial_monomials={k:v['collected_monomials'] for k,v in scalar_records.items()},norms=[r['full_raw_free_norm'] for r in rows],cartan_terms=[r['complete_Cartan_terms_matched'] for r in rows],resources=report['resources'])),flush=True)


if __name__ == '__main__':
    main()
