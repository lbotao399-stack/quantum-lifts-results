"""Full length-eight literal cocycles and an exact Cartan independence minor.

All eighteen prospective successive dotted-spin coupling recipes are retained,
including identically zero or linearly dependent products. Every native trace
and every diagonal coefficient is checked in the two frozen literal engines.
"""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
import importlib.util
import json
from math import comb, factorial, gcd
from pathlib import Path
import resource
import signal
import sys
import time

PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]
LITERAL_PACKAGE = PACKAGE.parent / "su3_native_continuation_20261213"
sys.path.insert(0, str(LITERAL_PACKAGE))
from closed_classes import load_inputs, add
from closed_six import bareiss, rational_determinant


def prospective_recipes():
    recipes = []
    for a in range(5):
        for b in range(a, 5-a):
            for c in range(b, 5-a-b):
                n = 4-a-b-c
                for k in range(min(a, b)+1):
                    if a == b and k % 2:
                        continue
                    m = a+b-2*k
                    for ell in range(min(m, c)+1):
                        highest = m+c-2*ell
                        for branch, scalar in (("plus", n+1), ("minus", n-1)):
                            if scalar < 0 or abs(highest-scalar) != 1:
                                continue
                            final = (highest+scalar-1)//2
                            assert 0 <= final <= min(highest, scalar)
                            recipes.append([a, b, c, n, k, ell, branch, final])
    return recipes


def calculate():
    started = time.monotonic()
    registration_path = PACKAGE / "closed_eight_registration.json"
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["source_sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    budget = registration["resources"]
    resource.setrlimit(resource.RLIMIT_AS, (budget["address_space_bytes"],)*2)
    resource.setrlimit(resource.RLIMIT_CPU, (budget["cpu_seconds"], budget["cpu_seconds"]+1))
    signal.alarm(budget["elapsed_seconds"])
    manifest, production, independent = load_inputs()
    assert sha256((LITERAL_PACKAGE/"inputs/prior_literal/manifest.json").read_bytes()).hexdigest() == registration["prior_inputs_manifest_sha256"]
    assert prospective_recipes() == registration["recipes"]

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
                    if factor:
                        changed_word = word[:i]+(trace[:j]+(changed,)+trace[j+1:],)+word[i+1:]
                        sign, changed_word = normalize(changed_word)
                        if sign:
                            add(result, changed_word, coefficient*factor*sign)
        return dict(result)

    @cache
    def derivative(seed, plus, minus):
        assert plus >= 0 and minus >= 0
        if not plus and not minus:
            return seeds[seed]
        previous = derivative(seed, plus-int(bool(plus)), minus-int(not plus))
        return letter_operation(previous, "plus" if plus else "minus")

    def accumulate(target, source, coefficient=1):
        for word, value in source.items():
            add(target, word, coefficient*value)

    def multiply(left, right):
        result = Counter()
        for first, x in left.items():
            for second, y in right.items():
                sign, word = normalize(first+second)
                if sign:
                    add(result, word, sign*x*y)
        return dict(result)

    def primitive(poly):
        divisor = 0
        for coefficient in poly.values():
            divisor = gcd(divisor, coefficient)
        if not divisor:
            return {}, 0
        if poly[min(poly)] < 0:
            divisor = -divisor
        assert all(coefficient % divisor == 0 for coefficient in poly.values())
        return {word: coefficient//divisor for word, coefficient in poly.items()}, divisor

    def couple(left, first_weight, right, second_weight, contractions):
        assert not letter_operation(left, "raise") and not letter_operation(right, "raise")
        lower_left, lower_right = [left], [right]
        for unused in range(contractions):
            lower_left.append(letter_operation(lower_left[-1], "lower"))
            lower_right.append(letter_operation(lower_right[-1], "lower"))
        result = Counter()
        for i in range(contractions+1):
            coefficient = (-1)**i*comb(contractions, i)*factorial(first_weight-i)*factorial(second_weight-contractions+i)
            accumulate(result, multiply(lower_left[i], lower_right[contractions-i]), coefficient)
        result, divisor = primitive(result)
        assert not letter_operation(result, "raise")
        return result, divisor

    @cache
    def pair(a, b, k):
        return couple(derivative("P", a, 0), a, derivative("P", b, 0), b, k)

    @cache
    def triple(a, b, c, k, ell):
        return couple(pair(a, b, k)[0], a+b-2*k, derivative("P", c, 0), c, ell)

    @cache
    def scalar_factor(n, branch):
        if branch == "plus":
            return derivative("Aplus", n, 0)
        assert branch == "minus" and n >= 1
        result = Counter(derivative("Aminus", n, 0))
        accumulate(result, derivative("Aplus", n-1, 1), -1)
        return dict(result)

    representatives, recipes_receipt = [], []
    for number, recipe in enumerate(registration["recipes"], 1):
        a, b, c, n, k, ell, branch, final = recipe
        highest, scalar = a+b+c-2*k-2*ell, n+(1 if branch == "plus" else -1)
        result, divisor = couple(triple(a, b, c, k, ell)[0], highest,
                                 scalar_factor(n, branch), scalar, final)
        representatives.append(result)
        recipes_receipt.append(dict(recipe=recipe, triple_highest_weight=highest,
                                    scalar_highest_weight=scalar, pair_divisor=pair(a,b,k)[1],
                                    triple_divisor=triple(a,b,c,k,ell)[1], final_divisor=divisor,
                                    trace_monomials=len(result)))
        print(json.dumps(dict(stage="constructed", representative=number, terms=len(result),
                              elapsed_seconds=time.monotonic()-started)), flush=True)
    letters = sorted({letter for poly in representatives for word in poly for trace in word for letter in trace})
    indices = {letter: i for i, letter in enumerate(letters)}
    native_path = ROOT / registration["native_letter_path"]
    native_hash = sha256(native_path.read_bytes()).hexdigest()
    assert native_hash == registration["native_letter_sha256"]
    spec = importlib.util.spec_from_file_location("native_relative_letters_eight", native_path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    for a, b, t in letters:
        literal = Counter((value, (left[0], left[1], len(left[2])), (right[0], right[1], len(right[2])))
                          for value, left, right in native.Q_letter((a, b, tuple(range(t)))))
        assert literal == Counter(independent.native_splits((a,b,t)))

    @cache
    def word_coefficients(word):
        first, second = production.differential(word, 0), independent.derivative(word)
        assert first == second
        first_cartan, second_cartan = production.cartan(word, indices, 0), independent.diagonal(word, indices)
        assert first_cartan == {mask*(2*len(letters)+1)+even+1: value
                                for (mask, even), value in second_cartan.items()}
        return first, second_cartan

    checks, diagonals = [], []
    for number, poly in enumerate(representatives, 1):
        classical, diagonal = Counter(), Counter()
        for word, coefficient in poly.items():
            assert sum(len(trace) for trace in word) == 8
            assert tuple(sum(letter[i] for trace in word for letter in trace) for i in range(3)) == (6,5,1)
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

    prime, pivots, selected_rows = registration["minor_selection_prime"], {}, []
    for key in sorted(set().union(*diagonals)):
        row = [poly.get(key,0) % prime for poly in diagonals]
        for column, basis in sorted(pivots.items()):
            coefficient = row[column]
            if coefficient:
                row = [(x-coefficient*y)%prime for x,y in zip(row,basis)]
        column = next((i for i,value in enumerate(row) if value), None)
        if column is None:
            continue
        inverse = pow(row[column], prime-2, prime)
        pivots[column] = [value*inverse%prime for value in row]
        selected_rows.append(key)
    selected_columns = sorted(pivots)
    minor = None
    if selected_columns:
        matrix = [[diagonals[column].get(key,0) for column in selected_columns] for key in selected_rows]
        determinant = bareiss(matrix)
        assert determinant != 0 and determinant == rational_determinant(matrix)
        def row_label(key):
            mask, even = key
            ghost_factors = [dict(jet=list(letters[i//2][:2]), diagonal=i%2)
                             for i in range(2*len(letters)) if mask>>i & 1]
            assert len(ghost_factors) == 7 and letters[even//2][2] == 1
            return dict(mask=str(mask), even=even, scalar_jet=list(letters[even//2][:2]),
                        scalar_diagonal=even%2, ordered_ghost_factors=ghost_factors)
        minor = dict(row_labels=[row_label(key) for key in selected_rows],
                     selected_columns_zero_based=selected_columns, matrix=matrix,
                     determinant=determinant, independent_fraction_determinant=determinant)
    signal.alarm(0)
    return dict(schema="su3-explicit-length-eight-closed-classes-v1", weight=[6,5,1,0,0], length=8,
                registration_sha256=sha256(registration_path.read_bytes()).hexdigest(),
                prior_inputs=manifest, native_letter_sha256=native_hash, letters=letters,
                recipes=recipes_receipt, checks=checks, selected_rank=len(selected_columns), cartan_minor=minor,
                status="six_independent_closed_classes" if len(selected_columns)>=6 else "sixfold_independence_not_established",
                representatives=[[[word,value] for word,value in sorted(poly.items())] for poly in representatives],
                cartan_polynomials=[[[str(mask),even,value] for (mask,even),value in sorted(poly.items())] for poly in diagonals],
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
    if result["status"] != "six_independent_closed_classes":
        raise SystemExit(1)
