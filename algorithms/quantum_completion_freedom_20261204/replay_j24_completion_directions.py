"""Exact native completion-direction check, independent of the upstream runtime.

Input is the 129 integer polynomials supplied in the named ZIP, compactly
re-encoded without coefficient or word changes. No closure or rank boolean is
trusted. The Q0 rule is the native Taylor-coefficient rule in the pinned
fortuity/full/letters.py; trace cyclicity and transpose are imposed literally.

Cartan coordinates are expanded symbolically over the integers. A nonzero
129 by 129 minor modulo 1000003 proves a rational rank lower bound. Cartan
restriction annihilates Q0 boundaries. This program does NOT replay the full
4678-dimensional finite-colour boundary maps or certify their upper ranks.

Run: python replay_j24_completion_directions.py
Only the Python standard library is required.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import gzip
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
PRIME = 1000003


def odd(letter):
    return len(letter[2]) % 2 == 0


def parity(word):
    return sum(map(odd, word)) % 2


@lru_cache(None)
def canonical_trace(word):
    if len(word) < 2:
        return 0, ()
    choices = {}
    nf = sum(map(odd, word))
    for initial, initial_sign in (
        (word, 1),
        (word[::-1], (-1) ** (len(word) + nf * (nf - 1) // 2)),
    ):
        current, sign = initial, initial_sign
        for _ in word:
            if current in choices and choices[current] != sign:
                return 0, ()
            choices[current] = sign
            sign *= (-1) ** (odd(current[0]) * sum(map(odd, current[1:])))
            current = current[1:] + current[:1]
    chosen = min(choices)
    return choices[chosen], chosen


def canonical_multi(words):
    sign, traces = 1, []
    for word in words:
        sg, trace = canonical_trace(word)
        if not sg:
            return 0, ()
        sign *= sg
        traces.append(trace)
    odds = [w for w in traces if parity(w)]
    if len(set(odds)) != len(odds):
        return 0, ()
    sign *= (-1) ** sum(a > b for i, a in enumerate(odds) for b in odds[i + 1:])
    return sign, tuple(sorted(traces))


@lru_cache(None)
def q_letter(letter):
    a, b, subset = letter
    terms = []
    for aa in range(a + 1):
        for bb in range(b + 1):
            for n in range(len(subset) + 1):
                for left in combinations(subset, n):
                    right = tuple(i for i in subset if i not in left)
                    first, second = (aa, bb, left), (a - aa, b - bb, right)
                    if not (aa + bb + len(left)) or not (a - aa + b - bb + len(right)):
                        continue
                    sign = (-1) ** (
                        len(subset) + ((len(left) + 1) % 2) * (len(right) % 2)
                        + sum(i > j for i in left for j in right)
                    )
                    terms.append((sign, first, second))
    return tuple(terms)


@lru_cache(None)
def word_action(words, action):
    result = defaultdict(int)
    previous_odd = 0
    for i, trace in enumerate(words):
        for j, letter in enumerate(trace):
            if action == 0:
                changes = [(c * (-1) ** previous_odd, (a, b)) for c, a, b in q_letter(letter)]
            elif action in (1, 2):
                a, b, subset = letter
                source, target = action, action - 1
                if source not in subset or target in subset:
                    changes = []
                else:
                    replaced = tuple(target if k == source else k for k in subset)
                    sign = (-1) ** sum(x > y for n, x in enumerate(replaced) for y in replaced[n + 1:])
                    changes = [(sign, ((a, b, tuple(sorted(replaced))),))]
            else:
                a, b, subset = letter
                changes = [(a + 1, ((a + 1, b - 1, subset),))] if b else []
            for coefficient, replacement in changes:
                changed = words[:i] + (trace[:j] + replacement + trace[j + 1:],) + words[i + 1:]
                sign, canonical = canonical_multi(changed)
                if sign:
                    result[canonical] += coefficient * sign
            previous_odd += odd(letter)
    return {w: c for w, c in result.items() if c}


def act(operator, action):
    result = defaultdict(int)
    for word, coefficient in operator.items():
        for target, factor in word_action(word, action).items():
            result[target] += coefficient * factor
    return {w: c for w, c in result.items() if c}


def word_weight(word):
    letters = [letter for trace in word for letter in trace]
    return (
        sum(x[0] for x in letters), sum(x[1] for x in letters),
        *(sum(i in x[2] for x in letters) for i in range(3)),
    ), len(letters)


@lru_cache(None)
def cartan_word(word):
    """Exact diagonal Sp(3) evaluation in independent even/odd variables.

    Each trace contributes 2 times a sum over its three Cartan coordinates
    when its length is even; odd length has opposite diagonal contributions.
    Odd variables are sorted with Koszul signs and square to zero.
    """
    if any(len(trace) % 2 for trace in word):
        return {}
    result = defaultdict(int)
    for colours in product(range(3), repeat=len(word)):
        even_variables, odd_variables = [], []
        for colour, trace in zip(colours, word):
            for letter in trace:
                variable = letter + (colour,)
                (odd_variables if odd(letter) else even_variables).append(variable)
        if len(set(odd_variables)) != len(odd_variables):
            continue
        sign = (-1) ** sum(a > b for i, a in enumerate(odd_variables) for b in odd_variables[i + 1:])
        monomial = (tuple(sorted(even_variables)), tuple(sorted(odd_variables)))
        result[monomial] += (2 ** len(word)) * sign
    return {m: c for m, c in result.items() if c}


def cartan(operator):
    result = defaultdict(int)
    for word, coefficient in operator.items():
        for monomial, value in cartan_word(word).items():
            result[monomial] += coefficient * value
    return {m: c for m, c in result.items() if c}


def independent_rows(rows):
    """Sparse elimination with an explicit determinant for the chosen columns."""
    pivots, basis, determinant = [], {}, 1
    for row in rows:
        reduced = {m: c % PRIME for m, c in row.items() if c % PRIME}
        for pivot in pivots:
            value = reduced.get(pivot, 0)
            if value:
                for monomial, coefficient in basis[pivot].items():
                    result = (reduced.get(monomial, 0) - value * coefficient) % PRIME
                    if result:
                        reduced[monomial] = result
                    else:
                        reduced.pop(monomial, None)
        if not reduced:
            continue
        pivot = min(reduced)
        leading = reduced[pivot]
        determinant = determinant * leading % PRIME
        inverse = pow(leading, -1, PRIME)
        basis[pivot] = {m: c * inverse % PRIME for m, c in reduced.items()}
        pivots.append(pivot)
    return pivots, determinant


def main():
    started = time.monotonic()
    source = HERE / 'native_inputs/j24_completion_129.json.gz'
    data = json.loads(gzip.decompress(source.read_bytes()))
    operators = []
    for polynomial in data['operators']:
        operator = {}
        for coefficient, words in polynomial:
            word = tuple(tuple((a, b, tuple(subset)) for a, b, subset in trace) for trace in words)
            sign, canonical = canonical_multi(word)
            assert sign
            operator[canonical] = operator.get(canonical, 0) + sign * coefficient
            assert word_weight(word) == ((2, 2, 4, 1, 1), 8)
        assert not any(act(operator, action) for action in range(4))
        operators.append(operator)
    assert len(operators) == 129
    polynomials = [cartan(operator) for operator in operators]
    pivots, determinant = independent_rows(polynomials)
    assert len(pivots) == 129 and determinant
    # A concrete protected product: each factor is separately Q0-closed and
    # omits a flavour, forcing every Q_n with n>=1 to vanish by the native rule.
    first_word, first_coefficient = next(iter(operators[0].items()))
    assert len(operators[0]) == 1 and first_coefficient == 1
    factors = []
    for trace in first_word:
        assert not act({(trace,): 1}, 0)
        weight, length = word_weight((trace,))
        assert length == 2 and min(weight[2:]) == 0
        factors.append({'native_trace': trace, 'native_weight': weight, 'literal_q0_zero': True,
                        'higher_q_zero_by_missing_flavour': True})
    certificate = {
        'input_sha256': hashlib.sha256(source.read_bytes()).hexdigest(),
        'source_sha256': data['source_sha256'],
        'source_archive_sha256': data['source_archive_sha256'],
        'rational_classical_lower_bound': 129,
        'full_finite_colour_upper_rank_replayed': False,
        'integer_closure_and_three_raising_checks': 4 * len(operators),
        'all_weights': [2, 2, 4, 1, 1], 'length': 8,
        'cartan_polynomial_columns': len(set().union(*(p.keys() for p in polynomials))),
        'minor_prime': PRIME, 'minor_order': len(pivots), 'minor_determinant': determinant,
        'cartan_pivot_monomials': pivots,
        'explicit_protected_product_factors': factors,
        'elapsed_seconds': time.monotonic() - started,
    }
    destination = HERE / 'j24_completion_directions_receipt.json'
    destination.write_text(json.dumps(certificate, indent=2) + '\n')
    print(json.dumps({k: v for k, v in certificate.items() if k not in ('cartan_pivot_monomials', 'explicit_protected_product_factors')}, indent=2))


if __name__ == '__main__':
    main()
