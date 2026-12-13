"""Two exact descendants of the inherited finite-colour seven-letter class.

The seed is closed after the full three-colour trace identities. We verify
the complete literal intertwining identities with its nonzero unreduced
residual; we never assert that this residual vanishes in the free trace
algebra. A new coefficient minor tests independence from the six products.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
import json
from math import gcd, lcm
from pathlib import Path
import resource
import signal

from closed_classes import load_inputs, add
from closed_six import bareiss, rational_determinant


PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]


def word(value):
    return tuple(tuple((a, b, len(t) if isinstance(t, list) else t) for a, b, t in trace)
                 for trace in value)


def calculate():
    registration_path = PACKAGE/"closed_seven_primitive_registration.json"
    registration = json.loads(registration_path.read_bytes())
    for name, expected in registration["input_sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    resource.setrlimit(resource.RLIMIT_AS, (registration["resources"]["address_space_bytes"],)*2)
    cpu = registration["resources"]["cpu_seconds"]
    resource.setrlimit(resource.RLIMIT_CPU, (cpu, cpu+1))
    signal.alarm(registration["resources"]["elapsed_seconds"])
    manifest, production, independent = load_inputs()
    seed_path = ROOT/registration["seed"]
    seed = json.loads(seed_path.read_bytes())
    review = json.loads((ROOT/registration["seed_review"]).read_bytes())
    assert review["certificate_sha256"] == sha256(seed_path.read_bytes()).hexdigest()
    assert seed["weight"] == [5, 5, 0, 0, 0] and seed["length"] == 7
    assert seed["diagram"] == [5, 5] and seed["pure_negative"] == [1, 0, 0, 0, 0, 0]
    for name, expected in seed["input_sha256"].items():
        assert sha256((seed_path.parent/name).read_bytes()).hexdigest() == expected

    @cache
    def normalize(value):
        first = production.canon(value)
        assert first == independent.normalize(value)
        return first

    def canonical(poly):
        result = Counter()
        for value, coefficient in poly.items():
            sign, value = normalize(value)
            if sign:
                add(result, value, coefficient*sign)
        return dict(result)

    def plus(left, right, scale=1):
        result = Counter(left)
        for value, coefficient in right.items():
            add(result, value, scale*coefficient)
        return dict(result)

    def act(poly, kind):
        odd = kind in ("theta", "bar_plus", "bar_minus")
        result = Counter()
        for value, coefficient in poly.items():
            prefix = 0
            for i, trace in enumerate(value):
                for j, (a, b, t) in enumerate(trace):
                    factor, changed = 0, (a, b, t)
                    if kind == "plus":
                        changed, factor = (a+1, b, t), a+1
                    elif kind == "minus":
                        changed, factor = (a, b+1, t), b+1
                    elif kind == "raise" and b:
                        changed, factor = (a+1, b-1, t), a+1
                    elif kind == "theta" and not t:
                        changed, factor = (a, b, 1), 1
                    elif kind == "bar_plus" and not t and a:
                        changed, factor = (a-1, b, 1), 1
                    elif kind == "bar_minus" and not t and b:
                        changed, factor = (a, b-1, 1), 1
                    if factor:
                        new = value[:i]+(trace[:j]+(changed,)+trace[j+1:],)+value[i+1:]
                        sign, new = normalize(new)
                        if sign:
                            add(result, new, coefficient*factor*sign*(-1 if odd and prefix % 2 else 1))
                    prefix += 1-t
        return dict(result)

    @cache
    def classical_word(value):
        first = production.differential(value, 0)
        assert first == independent.derivative(value)
        return first

    def classical(poly):
        result = Counter()
        for value, coefficient in poly.items():
            for new, factor in classical_word(value).items():
                add(result, new, coefficient*factor)
        return dict(result)

    def primitive_integer(poly):
        denominator = lcm(*(value.denominator if isinstance(value, Fraction) else 1 for value in poly.values()))
        result = {value: int(coefficient*denominator) for value, coefficient in poly.items()}
        divisor = gcd(*result.values())
        if result[min(result)] < 0:
            divisor = -divisor
        return {value: coefficient//divisor for value, coefficient in result.items()}, str(Fraction(denominator, divisor))

    def first_descendant(poly):
        return act(act(poly, "theta"), "plus")

    def second_descendant(poly):
        # [raise, bar_plus] = -bar_minus in this literal jet convention.
        # The relative plus sign therefore cancels the raised contraction.
        return plus(act(act(act(poly, "bar_minus"), "minus"), "plus"),
                    act(act(act(poly, "bar_plus"), "plus"), "plus"))

    seed_trace, seed_scale = primitive_integer(canonical({word(value): Fraction(coefficient) for value, coefficient in seed["trace"]}))
    seed_classical, seed_raised = classical(seed_trace), act(seed_trace, "raise")
    assert len(seed_classical) == seed["unreduced_differential_terms"] == review["cancelled_derivative_terms"]
    assert len(seed_trace) == 229
    products = json.loads((PACKAGE/"closed_seven.json").read_bytes())
    products_review = json.loads((PACKAGE/"review_seven_products.json").read_bytes())
    assert products_review["negative_receipt_sha256"] == sha256((PACKAGE/"closed_seven.json").read_bytes()).hexdigest()
    selected_products = products_review["independent_representatives_one_based"]
    representatives = [{word(value): coefficient for value, coefficient in products["representatives"][i-1]}
                       for i in selected_products]
    descendants, identities = [], []
    for index, operation in enumerate((first_descendant, second_descendant), 1):
        raw = operation(seed_trace)
        raw_classical = classical(raw)
        raw_raised = act(raw, "raise")
        assert not plus(raw_classical, operation(seed_classical))
        assert not plus(raw_raised, operation(seed_raised), -1)
        integer, scale = primitive_integer(raw)
        descendants.append(integer)
        identities.append(dict(descendant=index, primitive_scale=scale,
                               raw_trace_terms=len(raw), raw_classical_residual_terms=len(raw_classical),
                               raw_raising_residual_terms=len(raw_raised),
                               literal_classical_intertwining_residual_terms=0,
                               literal_raising_intertwining_residual_terms=0,
                               closure_uses_inherited_finite_colour_seed=True))
        print(json.dumps(identities[-1]), flush=True)
    representatives.extend(descendants)
    letters = sorted({letter for poly in representatives+[seed_trace, seed_raised]
                      for value in poly for trace in value for letter in trace})
    indices = {letter: i for i, letter in enumerate(letters)}
    native_path = ROOT/registration["native_letter_path"]
    assert sha256(native_path.read_bytes()).hexdigest() == registration["native_letter_sha256"]
    spec = importlib.util.spec_from_file_location("native_relative_letters_primitive", native_path)
    native = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(native)
    for a, b, t in letters:
        literal = Counter((value, (left[0], left[1], len(left[2])), (right[0], right[1], len(right[2])))
                          for value, left, right in native.Q_letter((a, b, tuple(range(t)))))
        assert literal == Counter(independent.native_splits((a, b, t)))

    @cache
    def diagonal_word(value):
        first = production.cartan(value, indices, 0)
        second = independent.diagonal(value, indices)
        assert first == {mask*(2*len(letters)+1)+even+1: coefficient
                         for (mask, even), coefficient in second.items()}
        return second

    def diagonal(poly):
        result = Counter()
        for value, coefficient in poly.items():
            for key, factor in diagonal_word(value).items():
                add(result, key, coefficient*factor)
        return dict(result)

    # The literal seed need not itself be a strict dotted highest vector.
    # Its class is the certified (5,5) singlet. This direct coefficient check
    # confirms that the raised seed has zero Cartan image, as required.
    seed_raised_diagonal = diagonal(seed_raised)
    assert not seed_raised_diagonal
    diagonals = []
    for i, poly in enumerate(representatives, 1):
        for value in poly:
            assert sum(map(len, value)) == 7
            assert tuple(sum(letter[j] for trace in value for letter in trace) for j in range(3)) == (6, 5, 1)
        cartan = diagonal(poly)
        diagonals.append(cartan)
        print(json.dumps(dict(representative=i, trace_terms=len(poly), Cartan_terms=len(cartan))), flush=True)
    basis, selected = {}, []
    prime = registration["minor_selection_prime"]
    for key in sorted(set().union(*diagonals)):
        row = [poly.get(key, 0) % prime for poly in diagonals]
        for pivot, vector in sorted(basis.items()):
            coefficient = row[pivot]
            if coefficient:
                row = [(a-coefficient*b) % prime for a, b in zip(row, vector)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inverse = pow(row[pivot], -1, prime)
            basis[pivot] = [value*inverse % prime for value in row]
            selected.append(key)
        if len(selected) == 8:
            break
    minor = None
    if len(selected) == 8:
        matrix = [[poly.get(key, 0) for poly in diagonals] for key in selected]
        determinant = bareiss(matrix)
        assert determinant and determinant == rational_determinant(matrix)
        labels = [dict(mask=str(mask), even=even, scalar_jet=list(letters[even//2][:2]),
                       scalar_diagonal=even % 2,
                       ordered_ghost_factors=[dict(jet=list(letters[i//2][:2]), diagonal=i % 2)
                                             for i in range(2*len(letters)) if mask >> i & 1])
                  for mask, even in selected]
        minor = dict(row_labels=labels, matrix=matrix, determinant=determinant)
    signal.alarm(0)
    return dict(schema="su3-seven-primitive-descendants-v1", weight=[6, 5, 1, 0, 0], length=7,
                registration_sha256=sha256(registration_path.read_bytes()).hexdigest(), prior_inputs=manifest,
                inherited_seed_review_sha256=sha256((ROOT/registration["seed_review"]).read_bytes()).hexdigest(),
                seed_integer_scale=seed_scale, seed_literal_classical_residual_terms=len(seed_classical),
                seed_literal_raising_terms=len(seed_raised), seed_raised_Cartan_terms=0,
                complete_seed_classical_residual=[[value, coefficient] for value, coefficient in sorted(seed_classical.items())],
                complete_seed_raising_residual=[[value, coefficient] for value, coefficient in sorted(seed_raised.items())],
                identities=identities, selected_product_representatives=selected_products,
                letters=letters, selected_rank=len(selected), Cartan_minor=minor,
                representatives=[[[value, coefficient] for value, coefficient in sorted(poly.items())] for poly in representatives],
                Cartan_polynomials=[[[str(mask), even, coefficient] for (mask, even), coefficient in sorted(poly.items())] for poly in diagonals],
                status="eight_independent_classically_closed_highest_classes" if minor else "independence_not_established",
                scope="The last two representatives are closed modulo inherited full finite-colour identities; their classes are highest by the certified seed module and literal intertwining. No claim that unreduced classical or raising residuals vanish as free traces. H7 is at least eight; no global census or scoring claim.",
                score_change=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(dict(status=result["status"], selected_rank=result["selected_rank"],
                          determinant=result["Cartan_minor"]["determinant"] if result["Cartan_minor"] else None,
                          score_change=0)))
    if result["status"] != "eight_independent_classically_closed_highest_classes":
        raise SystemExit(1)
