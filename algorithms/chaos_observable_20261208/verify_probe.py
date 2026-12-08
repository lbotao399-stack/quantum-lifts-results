#!/usr/bin/env python3
"""Independent exact Fraction/sparse-summation verification of the probe.

Imports neither build_probe.py, python-flint, SymPy, nor the native runtime.
The inherited finite physical Gram matrices are explicit authenticated
inputs. This is a new complete insertion reconstruction, not a claim of
freshly evaluating the earlier complete colour Wick calculation.
"""

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import copy
import gzip
import hashlib
import json
import math
import time

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "physical_block_20261124"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)


def matrix(rows):
    return [[Fraction(value) for value in row] for row in rows]


def export(rows):
    return [[str(value) for value in row] for row in rows]


def transpose(rows):
    return [list(column) for column in zip(*rows)]


def zeros(rows, columns):
    return [[Fraction() for _ in range(columns)] for _ in range(rows)]


def multiply(first, second):
    answer = zeros(len(first), len(second[0]))
    sparse_second = [[(j, value) for j, value in enumerate(row) if value]
                     for row in second]
    for i, row in enumerate(first):
        for k, left in enumerate(row):
            if left:
                for j, right in sparse_second[k]:
                    answer[i][j] += left * right
    return answer


def vector_product(rows, vector):
    return [sum((entry * vector[j] for j, entry in enumerate(row)
                 if entry and vector[j]), Fraction()) for row in rows]


def solve(first, second):
    """Complete rational Gauss-Jordan solve; no imported matrix backend."""
    size = len(first)
    width = len(second[0])
    rows = [list(first[i]) + list(second[i]) for i in range(size)]
    for k in range(size):
        pivot = next(i for i in range(k, size) if rows[i][k])
        rows[k], rows[pivot] = rows[pivot], rows[k]
        divisor = rows[k][k]
        rows[k] = [entry / divisor for entry in rows[k]]
        for i in range(size):
            if i != k and rows[i][k]:
                coefficient = rows[i][k]
                rows[i] = [a - coefficient * b for a, b in zip(rows[i], rows[k])]
    assert all(rows[i][j] == (i == j) for i in range(size) for j in range(size))
    return [row[size:size + width] for row in rows]


def positive_pivots(rows):
    """Exact rational LDL diagonal, with every off-diagonal entry retained."""
    assert rows == transpose(rows)
    size = len(rows)
    lower = zeros(size, size)
    diagonal = []
    for j in range(size):
        pivot = rows[j][j] - sum((lower[j][k] ** 2 * diagonal[k]
                                 for k in range(j)), Fraction())
        assert pivot > 0, "A claimed strictly positive form is not positive."
        diagonal.append(pivot)
        lower[j][j] = 1
        for i in range(j + 1, size):
            lower[i][j] = (rows[i][j] - sum(
                (lower[i][k] * diagonal[k] * lower[j][k]
                 for k in range(j)), Fraction())) / pivot
    return diagonal


def charpoly_and_traces(action):
    """Newton identities from all exact traces, independent of FLINT charpoly."""
    size = len(action)
    power = [[Fraction(i == j) for j in range(size)] for i in range(size)]
    traces = []
    descending = [Fraction(1)]
    for order in range(1, size + 1):
        power = multiply(power, action)
        traces.append(sum((power[i][i] for i in range(size)), Fraction()))
        coefficient = -sum((descending[order - j] * traces[j - 1]
                            for j in range(1, order + 1)), Fraction()) / order
        descending.append(coefficient)
    return list(reversed(descending)), traces


def polynomial_product(first, second):
    answer = [Fraction() for _ in range(len(first) + len(second) - 1)]
    for i, left in enumerate(first):
        for j, right in enumerate(second):
            answer[i + j] += left * right
    return answer


def decoded(word):
    return tuple(tuple((a, b, tuple(indices)) for a, b, indices in trace)
                 for trace in word)


def polynomial(rows):
    answer = defaultdict(Fraction)
    for coefficient, word in rows:
        answer[decoded(word)] += Fraction(coefficient)
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def letter_parity(letter):
    return (1 - len(letter[2])) % 2


@lru_cache(None)
def canonical_trace(trace):
    """Independent signed cyclic/reversal enumeration in the symplectic trace."""
    odd = sum(letter_parity(letter) for letter in trace)
    reverse_sign = (-1) ** (len(trace) + odd * (odd - 1) // 2)
    candidates = defaultdict(set)
    for oriented, orientation_sign in ((trace, 1), (trace[::-1], reverse_sign)):
        for cut in range(len(trace)):
            left = sum(letter_parity(letter) for letter in oriented[:cut])
            sign = orientation_sign * (-1) ** (left * (odd - left))
            candidates[oriented[cut:] + oriented[:cut]].add(sign)
    least = min(candidates)
    if len(candidates[least]) != 1:
        return 0, ()
    return next(iter(candidates[least])), least


def canonical_word(word):
    traces = []
    sign = 1
    for trace in word:
        coefficient, canonical = canonical_trace(trace)
        if not coefficient:
            return 0, ()
        traces.append(canonical)
        sign *= coefficient
    parity = [sum(letter_parity(letter) for letter in trace) % 2 for trace in traces]
    for i in range(len(traces)):
        for j in range(i + 1, len(traces)):
            if traces[i] == traces[j] and parity[i] and parity[j]:
                return 0, ()
            if traces[i] > traces[j] and parity[i] and parity[j]:
                sign = -sign
    return sign, tuple(sorted(traces))


def flavour_permutation(source, permutation):
    answer = defaultdict(Fraction)
    for word, coefficient in source.items():
        changed_word = []
        sign = 1
        for trace in word:
            changed_trace = []
            for a, b, indices in trace:
                changed = [permutation[index] for index in indices]
                sign *= (-1) ** sum(changed[i] > changed[j]
                                    for i in range(len(changed))
                                    for j in range(i + 1, len(changed)))
                changed_trace.append((a, b, tuple(sorted(changed))))
            changed_word.append(tuple(changed_trace))
        canonical_sign, canonical = canonical_word(tuple(changed_word))
        if canonical_sign:
            answer[canonical] += coefficient * sign * canonical_sign
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def combine(basis, indices, coordinates):
    answer = defaultdict(Fraction)
    for index, coefficient in zip(indices, coordinates):
        if coefficient:
            for word, value in basis[index].items():
                answer[word] += coefficient * value
    return {word: coefficient for word, coefficient in answer.items() if coefficient}


def row_weights(row):
    values = set()
    wrong_values = set()
    for word in row:
        proper = sum((Fraction(1, a + b + 1)
                      for trace in word for a, b, indices in trace
                      if len(indices) == 1), Fraction())
        wrong = sum(len(indices) == 1
                    for trace in word for a, b, indices in trace)
        values.add(proper)
        wrong_values.add(Fraction(wrong))
    assert len(values) == len(wrong_values) == 1
    return values.pop(), wrong_values.pop()


def require_contract(packet):
    assert [record["native_length"] for record in packet["blocks"]] == [5, 6, 7, 8]
    assert [record["physical_multiplicity"] for record in packet["blocks"]] == [0, 21, 1, 1]
    assert len(packet["sqrt30_times_physical_probe"]) == 23
    assert all(len(row) == 23 for row in packet["sqrt30_times_physical_probe"])
    assert len(packet["complete_flavour_sqrt30_times_physical_probe"]) == 69
    assert all(len(row) == 69 for row in packet["complete_flavour_sqrt30_times_physical_probe"])
    assert packet["gate_complete"] is False
    assert packet["physical_chaos_claim"] is False


def reject(name, operation):
    try:
        operation()
    except (AssertionError, ValueError):
        return {"control": name, "rejected": True}
    raise AssertionError("A deliberate corruption was accepted: " + name)


def assert_equal(first, second):
    assert first == second, "Complete exact mathematical objects differ."


def mod_trim(polynomial):
    while polynomial and polynomial[-1] == 0:
        polynomial.pop()
    return polynomial


def mod_remainder(first, second, prime):
    result = mod_trim([coefficient % prime for coefficient in first])
    divisor = mod_trim([coefficient % prime for coefficient in second])
    inverse = pow(divisor[-1], -1, prime)
    while len(result) >= len(divisor):
        coefficient = result[-1] * inverse % prime
        shift = len(result) - len(divisor)
        for i, value in enumerate(divisor):
            result[i + shift] = (result[i + shift] - coefficient * value) % prime
        mod_trim(result)
    return result


def mod_product(first, second, modulus, prime):
    result = [0] * (len(first) + len(second) - 1)
    for i, left in enumerate(first):
        for j, right in enumerate(second):
            result[i + j] = (result[i + j] + left * right) % prime
    return mod_remainder(result, modulus, prime)


def mod_power(polynomial, exponent, modulus, prime):
    result = [1]
    while exponent:
        if exponent % 2:
            result = mod_product(result, polynomial, modulus, prime)
        polynomial = mod_product(polynomial, polynomial, modulus, prime)
        exponent //= 2
    return result


def mod_gcd(first, second, prime):
    while second:
        first, second = second, mod_remainder(first, second, prime)
    inverse = pow(first[-1], -1, prime)
    return [coefficient * inverse % prime for coefficient in first]


def irreducibility_witness(coefficients):
    assert len(coefficients) == 22 and coefficients[-1] == 1
    for prime in range(2, 10000):
        if any(prime % divisor == 0 for divisor in range(2, math.isqrt(prime) + 1)):
            continue
        if any(coefficient.denominator % prime == 0 for coefficient in coefficients):
            continue
        modulus = [coefficient.numerator * pow(coefficient.denominator, -1, prime) % prime
                   for coefficient in coefficients]
        frobenius = [0, 1]
        checks = []
        failed = False
        for order in range(1, 22):
            frobenius = mod_power(frobenius, prime, modulus, prime)
            if order in (3, 7, 21):
                difference = list(frobenius) + [0] * max(0, 2 - len(frobenius))
                difference[1] = (difference[1] - 1) % prime
                difference = mod_trim(difference)
                if order == 21:
                    if difference:
                        failed = True
                    checks.append({"power": 21, "x_p_power_minus_x_remainder": difference})
                else:
                    gcd = mod_gcd(modulus, difference, prime)
                    if gcd != [1]:
                        failed = True
                    checks.append({"power": order, "gcd": gcd})
                if failed:
                    break
        if not failed:
            return {"prime": prime, "degree": 21,
                    "reduced_monic_coefficients_ascending": modulus,
                    "prime_divisors_of_degree": [3, 7], "checks": checks,
                    "irreducible_over_rationals": True}
    raise AssertionError("No finite-field irreducibility witness found in the declared search.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", type=Path, default=HERE / "probe.json")
    parser.add_argument("--output", type=Path, default=HERE / "independent-probe.json")
    args = parser.parse_args()
    started = time.process_time()
    probe_bytes = args.probe.read_bytes()
    probe_hash = hashlib.sha256(probe_bytes).hexdigest()
    production_code_hash = digest(HERE / "build_probe.py")
    verifier_code_hash = digest(Path(__file__))
    packet = json.loads(probe_bytes)
    require_contract(packet)
    original_manifest = {record["path"]: record
                         for record in read(SOURCE / "MANIFEST.json")["files"]}
    for name, expected in packet["input_sha256"].items():
        assert digest(SOURCE / name) == expected
        if name in original_manifest:
            assert expected == original_manifest[name]["sha256"]
    states_packet = read(SOURCE / "physical_representatives.json.gz")
    metric_packet = read(SOURCE / "physical_metric.json.gz")
    all_states = states_packet["multiplicity_representatives"]
    assert [state["multiplicity_index"] for state in all_states] == list(range(23))
    gram_result = zeros(23, 23)
    probe_result = zeros(23, 23)
    wrong_derivative_result = zeros(23, 23)
    complete_records = []
    monomials = 0
    raw_divisors = []
    generalized_polynomials = []
    moments = [Fraction() for _ in range(6)]
    charpoly_21 = None
    primitive_polynomials = []
    native_weight_table = {5: (3, 3, 1, 0, 0), 6: (2, 2, 2, 1, 1),
                           7: (1, 1, 3, 2, 2), 8: (0, 0, 4, 3, 3)}
    for length, production in zip((5, 6, 7, 8), packet["blocks"]):
        frame = read(SOURCE / f"frames_Y{length}_offset0.json.gz")
        finite = read(SOURCE / f"finite_metric_Y{length}.json.gz")
        harmonic = read(SOURCE / f"harmonic_Y{length}.json.gz")
        basis = [polynomial(row) for fermions in sorted(frame["basis"], key=int)
                 for row in frame["basis"][fermions]]
        weights, wrong_weights = [], []
        for row in basis:
            for word in row:
                assert sum(map(len, word)) == length
                actual_weight = (
                    sum(letter[0] for trace in word for letter in trace),
                    sum(letter[1] for trace in word for letter in trace),
                ) + tuple(sum(index in letter[2] for trace in word for letter in trace)
                          for index in range(3))
                assert actual_weight == native_weight_table[length]
            weight, wrong = row_weights(row)
            weights.append(weight)
            wrong_weights.append(wrong)
            monomials += len(row)
        assert [str(weight) for weight in weights] == production["all_formal_row_weights"]
        indices = finite["independent_basis_indices"]
        assert indices == harmonic["finite_basis_indices"] == production["independent_basis_indices"]
        finite_weights = [weights[index] for index in indices]
        finite_wrong = [wrong_weights[index] for index in indices]
        gram = matrix(finite["physical_gram"])
        assert len(gram) == production["finite_dimension"]
        assert gram == transpose(gram)
        for i, row in enumerate(gram):
            for j, entry in enumerate(row):
                if entry:
                    assert finite_weights[i] == finite_weights[j]
        embedding = matrix(finite["embedding_of_all_formal_rows"])
        relations = matrix(finite["null_relations"])
        for i, row in enumerate(embedding):
            for j, entry in enumerate(row):
                if entry:
                    assert finite_weights[i] == weights[j]
        if relations and relations[0]:
            assert not any(any(row) for row in multiply(embedding, relations))
        incoming = matrix(harmonic["incoming_pairing"])
        outgoing = matrix(harmonic["outgoing_gram"])
        raw_harmonic = matrix(harmonic["harmonic_coefficients"])
        states = [state for state in all_states if state["native_length"] == length]
        assert len(states) == production["physical_multiplicity"]
        coordinates = []
        for state in states:
            column = state["within_length_index"]
            raw = [row[column] for row in raw_harmonic]
            full_raw = combine(basis, indices, raw)
            assert full_raw and all(value.denominator == 1 for value in full_raw.values())
            divisor = math.gcd(*(value.numerator for value in full_raw.values()))
            if full_raw[min(full_raw)] < 0:
                divisor = -divisor
            primitive = {word: value / divisor for word, value in full_raw.items()}
            assert all(value.denominator == 1 for value in primitive.values())
            assert math.gcd(*(abs(value.numerator) for value in primitive.values())) == 1
            assert primitive[min(primitive)] > 0
            assert primitive == polynomial(state["highest_weight_polynomial"])
            coordinate = [value / divisor for value in raw]
            assert coordinate == [Fraction(value) for value in state["finite_basis_coordinates"]]
            assert combine(basis, indices, coordinate) == primitive
            assert not any(vector_product(incoming, coordinate))
            assert not any(vector_product(outgoing, coordinate))
            coordinates.append(coordinate)
            raw_divisors.append({"multiplicity_index": state["multiplicity_index"],
                                 "raw_harmonic_to_primitive_divisor": str(divisor),
                                 "full_trace_terms": len(primitive)})
            primitive_polynomials.append(primitive)
        blocks = [zeros(len(states), len(states)) for _ in range(3)]
        for j, right in enumerate(coordinates):
            paired = vector_product(gram, right)
            for i, left in enumerate(coordinates):
                products = [left[k] * paired[k] for k in range(len(left))]
                values = [sum(products, Fraction()),
                          sum((value * weight for value, weight in zip(products, finite_weights)), Fraction()),
                          sum((value * weight for value, weight in zip(products, finite_wrong)), Fraction())]
                ri, rj = states[i]["multiplicity_index"], states[j]["multiplicity_index"]
                for index, result in enumerate((gram_result, probe_result, wrong_derivative_result)):
                    result[ri][rj] = values[index]
                    blocks[index][i][j] = values[index]
        record = {"native_length": length, "formal_rows_checked": len(basis),
                  "finite_directions_checked": len(gram), "finite_relations_checked": len(relations[0]),
                  "harmonic_states_checked": len(states)}
        if states:
            assert blocks[0] == transpose(blocks[0]) and blocks[1] == transpose(blocks[1])
            record["physical_gram_positive_pivots"] = [str(value) for value in positive_pivots(blocks[0])]
            action = solve(blocks[0], blocks[1])
            polynomial_coefficients, traces = charpoly_and_traces(action)
            assert [str(value) for value in polynomial_coefficients] == production["spectrum"]["coefficients_ascending"]
            generalized_polynomials.append(polynomial_coefficients)
            if length == 6:
                charpoly_21 = polynomial_coefficients
                for order in range(6):
                    moments[order] += traces[order]
            else:
                for order in range(6):
                    moments[order] += action[0][0] ** (order + 1)
            lower, upper = {6: (0, 4), 7: (4, 6), 8: (6, 7)}[length]
            lower_form = [[blocks[1][i][j] - lower * blocks[0][i][j]
                           for j in range(len(states))] for i in range(len(states))]
            upper_form = [[upper * blocks[0][i][j] - blocks[1][i][j]
                           for j in range(len(states))] for i in range(len(states))]
            record["strict_scaled_eigenvalue_interval"] = [lower, upper]
            record["lower_positive_pivots"] = [str(value) for value in positive_pivots(lower_form)]
            record["upper_positive_pivots"] = [str(value) for value in positive_pivots(upper_form)]
            record["characteristic_polynomial_ascending"] = [str(value) for value in polynomial_coefficients]
        complete_records.append(record)
        print(f"independent length {length}: all {len(basis)} rows, {len(states)} normalized states", flush=True)
    assert monomials == packet["formal_monomial_occurrences_checked"] == 51368
    assert gram_result == matrix(metric_packet["highest_weight_multiplicity_gram"])
    assert gram_result == matrix(packet["physical_metric"])
    assert probe_result == matrix(packet["sqrt30_times_physical_probe"])
    assert probe_result == transpose(probe_result)
    full_probe = zeros(69, 69)
    full_gram = zeros(69, 69)
    for i in range(23):
        for j in range(23):
            for flavour in range(3):
                full_probe[3 * i + flavour][3 * j + flavour] = probe_result[i][j]
                full_gram[3 * i + flavour][3 * j + flavour] = gram_result[i][j]
    full_records = states_packet["all_flavour_weight_states"]
    assert len(full_records) == 69
    for i, state in enumerate(all_states):
        leading = primitive_polynomials[i]
        t = 8 - state["native_length"]
        middle = {word: value * (-1) ** (3 - t)
                  for word, value in flavour_permutation(leading, (1, 0, 2)).items()}
        last = flavour_permutation(leading, (2, 0, 1))
        for flavour, expected in enumerate((leading, middle, last)):
            record = full_records[3 * i + flavour]
            assert record["multiplicity_index"] == i
            assert record["polynomial"]
            assert polynomial(record["polynomial"]) == expected
    assert full_gram == matrix(metric_packet["complete_flavour_irreducible_representation_gram"])
    assert full_probe == matrix(packet["complete_flavour_sqrt30_times_physical_probe"])
    action = solve(gram_result, probe_result)
    assert action == matrix(packet["rational_action_for_generalized_spectrum"])
    polynomial_coefficients = [Fraction(1)]
    for block_polynomial in generalized_polynomials:
        polynomial_coefficients = polynomial_product(polynomial_coefficients, block_polynomial)
    assert [str(value) for value in polynomial_coefficients] == packet["spectrum"]["coefficients_ascending"]
    reconstructed_factors = [Fraction(packet["spectrum"]["factorization_constant"])]
    for factor in packet["spectrum"]["factors"]:
        for _ in range(factor["multiplicity"]):
            reconstructed_factors = polynomial_product(reconstructed_factors,
                [Fraction(value) for value in factor["coefficients_ascending"]])
    assert reconstructed_factors == polynomial_coefficients
    assert [str(value) for value in moments] == [record["trace_of_rational_action_power"]
                                                for record in packet["invariant_moments"]]
    change = matrix(metric_packet["exact_integer_basis_change"])
    assert change == matrix(packet["basis_change"])
    changed_gram = multiply(multiply(transpose(change), gram_result), change)
    changed_probe = multiply(multiply(transpose(change), probe_result), change)
    assert changed_gram == matrix(packet["changed_metric"])
    assert changed_probe == matrix(packet["changed_sqrt30_times_probe"])
    assert solve(changed_gram, changed_probe) == solve(change, multiply(action, change))
    finite_field = irreducibility_witness(charpoly_21)
    published_finite_field = packet["degree21_irreducibility_certificate"]
    assert published_finite_field["prime"] == finite_field["prime"] == 163
    published_reduction = published_finite_field["reduced_integer_coefficients_ascending"]
    assert len(published_reduction) == 22 and published_reduction[-1] % 163
    leading_inverse = pow(published_reduction[-1], -1, 163)
    assert [value * leading_inverse % 163 for value in published_reduction] == (
        finite_field["reduced_monic_coefficients_ascending"])
    controls = []
    assert wrong_derivative_result != probe_result
    controls.append(reject("replace every 1/(a+b+1) by 1", lambda: assert_equal(wrong_derivative_result, probe_result)))
    omitted = copy.deepcopy(packet)
    omitted["blocks"] = [record for record in omitted["blocks"] if record["native_length"] != 7]
    controls.append(reject("omit the entire fortuitous native-length-seven block", lambda: require_contract(omitted)))
    wrong_normalization = [[2 * entry for entry in row] for row in probe_result]
    controls.append(reject("double the normalized physical probe", lambda: assert_equal(wrong_normalization, probe_result)))
    wrong_flavour = copy.deepcopy(full_probe)
    wrong_flavour[0][1] = 1
    controls.append(reject("insert a forbidden cross-flavour matrix entry", lambda: assert_equal(wrong_flavour, full_probe)))
    wrong_primitive = {word: 2 * value for word, value in primitive_polynomials[0].items()}
    controls.append(reject("double one primitive physical state while retaining its declared representative",
                           lambda: assert_equal(wrong_primitive, polynomial(all_states[0]["highest_weight_polynomial"]))))
    assert digest(args.probe) == probe_hash, "Probe changed during the independent run."
    assert digest(HERE / "build_probe.py") == production_code_hash
    assert digest(Path(__file__)) == verifier_code_hash
    receipt = {
        "passed": True, "probe_sha256": probe_hash,
        "code_sha256": verifier_code_hash,
        "production_code_sha256": production_code_hash,
        "method": "Standard-library Fraction sparse physical-pairing summation, independent trace canonicalization, exact rational elimination, Newton trace identities, LDL inequalities, and finite-field polynomial arithmetic.",
        "shared_inputs": "Previously published complete finite physical Wick Gram matrices and native basis/harmonic certificates; these are authenticated inherited inputs, not newly recomputed colour Wick contractions.",
        "input_sha256": packet["input_sha256"],
        "all_formal_rows_checked": 1539,
        "all_formal_monomial_occurrences_checked": monomials,
        "all_finite_directions_checked": 1168,
        "all_finite_relations_checked": 371,
        "all_primitive_physical_representatives_checked": 23,
        "all_flavour_polynomials_checked": 69,
        "all_multiplicity_metric_entries_checked": 529,
        "all_multiplicity_probe_entries_checked": 529,
        "all_complete_flavour_metric_entries_checked": 4761,
        "all_complete_flavour_probe_entries_checked": 4761,
        "local_Konishi_free_two_point_norm_squared": 30,
        "physical_probe_is_returned_form_divided_by": "sqrt(30)",
        "raw_state_normalization_checks": raw_divisors,
        "blocks": complete_records,
        "independent_degree21_irreducibility_certificate": finite_field,
        "generalized_characteristic_polynomial_checked": True,
        "all_six_invariant_moments_checked": True,
        "complete_mixed_basis_covariance_checked": True,
        "corruption_controls": controls,
        "physical_survivor_completeness_proved": False,
        "physical_chaos_claim": False, "gate_complete": False, "score_change": 0,
    }
    args.output.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"passed": True, "all_probe_entries": 529 + 4761,
                      "irreducibility_prime": finite_field["prime"],
                      "cpu_seconds": time.process_time() - started,
                      "output_sha256": digest(args.output)}), flush=True)


if __name__ == "__main__":
    main()
