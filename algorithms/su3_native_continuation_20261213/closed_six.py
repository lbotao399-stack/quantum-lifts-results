"""Exact length-six closed products and an integer Cartan independence minor.

The prospective registration fixes all coupling recipes and acceptance.
Every full literal representative, diagonal coefficient and selected minor
is retained. No modular zero is promoted to a rational zero.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
import json
from math import comb, factorial, gcd
from pathlib import Path
import resource
import signal
import time

from closed_classes import load_inputs, add


PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]


def bareiss(matrix):
    work = [row[:] for row in matrix]
    previous, sign = 1, 1
    for i in range(len(work)-1):
        pivot = next((j for j in range(i, len(work)) if work[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            work[i], work[pivot] = work[pivot], work[i]
            sign = -sign
        value = work[i][i]
        for j in range(i+1, len(work)):
            for k in range(i+1, len(work)):
                numerator = value*work[j][k]-work[j][i]*work[i][k]
                assert numerator % previous == 0
                work[j][k] = numerator // previous
            work[j][i] = 0
        previous = value
    return sign*work[-1][-1] if work else 1


def rational_determinant(matrix):
    work = [list(map(Fraction, row)) for row in matrix]
    result = Fraction(1)
    for i in range(len(work)):
        pivot = next((j for j in range(i, len(work)) if work[j][i]), None)
        if pivot is None:
            return 0
        if pivot != i:
            work[i], work[pivot] = work[pivot], work[i]
            result = -result
        value = work[i][i]
        result *= value
        for j in range(i+1, len(work)):
            factor = work[j][i]/value
            for k in range(i+1, len(work)):
                work[j][k] -= factor*work[i][k]
            work[j][i] = 0
    assert result.denominator == 1
    return result.numerator


def calculate():
    started = time.monotonic()
    registration_path = PACKAGE / "closed_six_registration.json"
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["source_sha256"].items():
        assert sha256((PACKAGE/name).read_bytes()).hexdigest() == expected
    budget = registration["resources"]
    resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],)*2)
    resource.setrlimit(resource.RLIMIT_CPU, (budget["cpu_seconds"], budget["cpu_seconds"]+1))
    signal.alarm(budget["elapsed_seconds"])
    manifest, production, independent = load_inputs()

    @cache
    def normalize(word):
        first = production.canon(word)
        assert first == independent.normalize(word)
        return first

    def canonical(poly):
        result = Counter()
        for word, coefficient in poly.items():
            sign, word = normalize(word)
            if sign:
                add(result, word, coefficient*sign)
        return dict(result)

    seeds = {
        "P": canonical({(((1, 0, 0), (0, 1, 0)),): 1}),
        "Aplus": canonical({(((0, 0, 1), (1, 0, 0)),): 1}),
        "Aminus": canonical({(((0, 0, 1), (0, 1, 0)),): 1}),
    }

    def letter_operation(poly, kind):
        result = Counter()
        for word, coefficient in poly.items():
            for i, trace in enumerate(word):
                for j, (a, b, t) in enumerate(trace):
                    if kind == "plus":
                        changed, factor = (a+1, b, t), a+1
                    elif kind == "minus":
                        changed, factor = (a, b+1, t), b+1
                    elif kind == "lower":
                        changed, factor = (a-1, b+1, t), b+1 if a else 0
                    elif kind == "raise":
                        changed, factor = (a+1, b-1, t), a+1 if b else 0
                    else:
                        raise ValueError(kind)
                    if not factor:
                        continue
                    new = word[:i]+(trace[:j]+(changed,)+trace[j+1:],)+word[i+1:]
                    sign, new = normalize(new)
                    if sign:
                        add(result, new, coefficient*factor*sign)
        return dict(result)

    @cache
    def derivative(seed, plus, minus):
        assert plus >= 0 and minus >= 0
        if not plus and not minus:
            return seeds[seed]
        kind = "plus" if plus else "minus"
        previous = derivative(seed, plus-int(bool(plus)), minus-int(not plus))
        return letter_operation(previous, kind)

    def multiply(left, right):
        result = Counter()
        for a, x in left.items():
            for b, y in right.items():
                sign, word = normalize(a+b)
                if sign:
                    add(result, word, sign*x*y)
        return dict(result)

    def accumulate(target, source, factor=1):
        for word, value in source.items():
            add(target, word, factor*value)

    @cache
    def pair(a, b, k):
        result = Counter()
        for i in range(k+1):
            accumulate(result, multiply(derivative("P", a-i, i),
                                        derivative("P", b-k+i, k-i)),
                       (-1)**i*comb(k, i))
        return dict(result)

    @cache
    def scalar_factor(n, branch):
        if branch == "plus":
            return derivative("Aplus", n, 0)
        assert branch == "minus" and n >= 1
        result = Counter(derivative("Aminus", n, 0))
        accumulate(result, derivative("Aplus", n-1, 1), -1)
        return dict(result)

    def descendants(poly, count):
        result = [poly]
        for unused in range(count):
            result.append(letter_operation(result[-1], "lower"))
        return result

    # Exhaust the three-factor representation couplings, including the
    # symmetry of the two even identical P factors, before native evaluation.
    recipes = []
    for a in range(7):
        for b in range(a, 7-a):
            n = 6-a-b
            for k in range(min(a, b)+1):
                if a == b and k % 2:
                    continue
                m = a+b-2*k
                for branch, ell in (("plus", n+1), ("minus", n-1)):
                    if ell < 0 or abs(m-ell) != 1:
                        continue
                    j = (m+ell-1)//2
                    assert 0 <= j <= min(m, ell)
                    recipes.append([a, b, n, k, branch, j])
    assert recipes == registration["recipes"]
    representatives, recipes_receipt = [], []
    for number, (a, b, n, k, branch, j) in enumerate(recipes, 1):
        m = a+b-2*k
        ell = n+1 if branch == "plus" else n-1
        left, right = pair(a, b, k), scalar_factor(n, branch)
        assert not letter_operation(left, "raise")
        assert not letter_operation(right, "raise")
        lower_left, lower_right = descendants(left, j), descendants(right, j)
        result = Counter()
        for i in range(j+1):
            coefficient = (-1)**i*comb(j, i)*factorial(m-i)*factorial(ell-j+i)
            accumulate(result, multiply(lower_left[i], lower_right[j-i]), coefficient)
        divisor = 0
        for coefficient in result.values():
            divisor = gcd(divisor, coefficient)
        if result and result[min(result)] < 0:
            divisor = -divisor
        assert divisor
        normalized = {word: coefficient//divisor for word, coefficient in result.items()}
        assert all(coefficient % divisor == 0 for coefficient in result.values())
        representatives.append(normalized)
        recipes_receipt.append(dict(recipe=[a, b, n, k, branch, j], pair_highest_weight=m,
                                    scalar_highest_weight=ell, raw_to_primitive_divisor=divisor,
                                    trace_monomials=len(normalized)))
        print(json.dumps(dict(stage="constructed", representative=number, terms=len(normalized),
                              elapsed_seconds=time.monotonic()-started)), flush=True)
    letters = sorted({letter for poly in representatives for word in poly for trace in word for letter in trace})
    indices = {letter: i for i, letter in enumerate(letters)}
    native_path = ROOT / registration["native_letter_path"]
    native_hash = sha256(native_path.read_bytes()).hexdigest()
    assert native_hash == registration["native_letter_sha256"]
    spec = importlib.util.spec_from_file_location("native_relative_letters_six", native_path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    for a, b, t in letters:
        literal = Counter((value, (left[0], left[1], len(left[2])), (right[0], right[1], len(right[2])))
                          for value, left, right in native.Q_letter((a, b, tuple(range(t)))))
        assert literal == Counter(independent.native_splits((a, b, t)))

    @cache
    def word_coefficients(word):
        first = production.differential(word, 0)
        second = independent.derivative(word)
        assert first == second
        first_cartan = production.cartan(word, indices, 0)
        second_cartan = independent.diagonal(word, indices)
        assert first_cartan == {mask*(2*len(letters)+1)+even+1: value
                                for (mask, even), value in second_cartan.items()}
        return first, second_cartan

    checks, diagonals = [], []
    for number, poly in enumerate(representatives, 1):
        classical, diagonal = Counter(), Counter()
        for word, coefficient in poly.items():
            assert sum(len(trace) for trace in word) == 6
            assert tuple(sum(letter[i] for trace in word for letter in trace) for i in range(3)) == (6, 5, 1)
            image, cartan = word_coefficients(word)
            accumulate(classical, image, coefficient)
            accumulate(diagonal, cartan, coefficient)
        raised = letter_operation(poly, "raise")
        assert not classical and not raised
        checks.append(dict(trace_monomials=len(poly), classical_residual_terms=len(classical),
                           dotted_raising_terms=len(raised), cartan_monomials=len(diagonal)))
        diagonals.append(dict(diagonal))
        print(json.dumps(dict(stage="verified", representative=number, checks=checks[-1],
                              elapsed_seconds=time.monotonic()-started)), flush=True)

    all_monomials = sorted(set().union(*diagonals))
    prime, pivots, selected = registration["minor_selection_prime"], {}, []
    for key in all_monomials:
        row = [poly.get(key, 0) % prime for poly in diagonals]
        for column, basis in sorted(pivots.items()):
            coefficient = row[column]
            if coefficient:
                row = [(x-coefficient*y) % prime for x, y in zip(row, basis)]
        column = next((i for i, value in enumerate(row) if value), None)
        if column is None:
            continue
        inverse = pow(row[column], prime-2, prime)
        pivots[column] = [x*inverse % prime for x in row]
        selected.append(key)
        if len(selected) == len(representatives):
            break

    def row_label(key):
        mask, even = key
        assert even >= 0
        ghost_factors = [dict(jet=list(letters[i//2][:2]), diagonal=i % 2)
                         for i in range(2*len(letters)) if mask >> i & 1]
        assert len(ghost_factors) == 5 and letters[even//2][2] == 1
        return dict(mask=str(mask), even=even, scalar_jet=list(letters[even//2][:2]),
                    scalar_diagonal=even % 2, ordered_ghost_factors=ghost_factors)

    minor = None
    if len(selected) == len(representatives):
        matrix = [[poly.get(key, 0) for poly in diagonals] for key in selected]
        determinant = bareiss(matrix)
        assert determinant and determinant == rational_determinant(matrix)
        minor = dict(row_labels=[row_label(key) for key in selected], matrix=matrix,
                     determinant=determinant, independent_fraction_determinant=determinant)
    signal.alarm(0)
    return dict(schema="su3-explicit-length-six-closed-classes-v1", weight=[6, 5, 1, 0, 0], length=6,
                registration_sha256=sha256(registration_path.read_bytes()).hexdigest(),
                prior_inputs=manifest, native_letter_sha256=native_hash, letters=letters,
                recipes=recipes_receipt, checks=checks, selected_rank=len(selected), cartan_minor=minor,
                status="nineteen_independent_closed_classes" if minor else "independence_not_established",
                representatives=[[[word, value] for word, value in sorted(poly.items())] for poly in representatives],
                cartan_polynomials=[[[str(mask), even, value] for (mask, even), value in sorted(poly.items())] for poly in diagonals],
                score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(dict(status=result["status"], selected_rank=result["selected_rank"],
                          determinant=result["cartan_minor"]["determinant"] if result["cartan_minor"] else None,
                          score_change=0)), flush=True)
    if result["status"] != "nineteen_independent_closed_classes":
        raise SystemExit(1)
