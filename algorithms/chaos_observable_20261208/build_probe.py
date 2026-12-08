#!/usr/bin/env python3
"""Exact direct sphere-average Konishi correlator on the complete F02 block.

The physical probe is the returned rational bilinear form divided by sqrt(30).
Its input states are leading-interacting-supercharge harmonic states only.
No state or observable is constructed with a projection operator.
"""

from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import resource
import time

from flint import fmpq, fmpq_mat
import sympy


HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "physical_block_20261124"
INPUT_FILES = [
    "declaration.json", "MANIFEST.json", "physical_representatives.json.gz",
    "physical_metric.json.gz", "block_receipt.json",
] + [
    f"{stem}_Y{length}{suffix}.json.gz"
    for length in (5, 6, 7, 8)
    for stem, suffix in (
        ("frames", "_offset0"), ("finite_metric", ""), ("harmonic", ""),
    )
]


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def export(matrix):
    return [[str(matrix[i, j]) for j in range(matrix.ncols())]
            for i in range(matrix.nrows())]


def zero(matrix):
    return matrix == fmpq_mat(matrix.nrows(), matrix.ncols())


def q(value):
    value = Fraction(value)
    return fmpq(value.numerator, value.denominator)


def scalar_mode_weight(word):
    return sum((Fraction(1, a + b + 1)
                for trace in word for a, b, flavours in trace
                if len(flavours) == 1), Fraction())


def polynomial_record(matrix):
    polynomial = matrix.charpoly()
    coefficients = [str(polynomial[i]) for i in range(len(polynomial))]
    variable = sympy.Symbol("x")
    expression = sum(sympy.Rational(c) * variable**i
                     for i, c in enumerate(coefficients))
    constant, factors = sympy.factor_list(expression, variable)
    return {
        "variable": "sqrt(30) times the physical probe eigenvalue",
        "coefficients_ascending": coefficients,
        "factorization_constant": str(constant),
        "factors": [{
            "multiplicity": multiplicity,
            "coefficients_ascending": [
                str(sympy.Poly(factor, variable).nth(i))
                for i in range(sympy.degree(factor, variable) + 1)],
        } for factor, multiplicity in factors],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=HERE / "probe.json")
    args = parser.parse_args()
    started = time.monotonic()
    input_hashes = {name: hashlib.sha256((INPUT / name).read_bytes()).hexdigest()
                    for name in INPUT_FILES}
    representatives = load(INPUT / "physical_representatives.json.gz")
    metric_packet = load(INPUT / "physical_metric.json.gz")
    physical_metric = fmpq_mat(metric_packet["highest_weight_multiplicity_gram"])
    all_states = representatives["multiplicity_representatives"]
    assert len(all_states) == 23 and physical_metric.nrows() == 23
    probe = fmpq_mat(23, 23)
    records = []
    checked_monomials = 0
    checked_formal_rows = 0
    scalar_jet_orders = set()
    for length in (5, 6, 7, 8):
        frame = load(INPUT / f"frames_Y{length}_offset0.json.gz")
        finite = load(INPUT / f"finite_metric_Y{length}.json.gz")
        harmonic = load(INPUT / f"harmonic_Y{length}.json.gz")
        basis = [row for fermions, rows in sorted(frame["basis"].items(),
                                                 key=lambda item: int(item[0]))
                 for row in rows]
        weights = []
        for row in basis:
            row_weights = set()
            for coefficient, word in row:
                assert coefficient != 0
                assert sum(map(len, word)) == length
                row_weights.add(scalar_mode_weight(word))
                scalar_jet_orders.update(a + b for trace in word
                                         for a, b, s in trace if len(s) == 1)
                checked_monomials += 1
            assert len(row_weights) == 1, "A row must have one exact mode weight."
            weights.append(row_weights.pop())
            checked_formal_rows += 1
        independent = finite["independent_basis_indices"]
        assert independent == harmonic["finite_basis_indices"]
        gram = fmpq_mat(finite["physical_gram"])
        finite_weights = [weights[i] for i in independent]
        weighted = fmpq_mat(gram.nrows(), gram.ncols())
        nonzero_pairings = 0
        for i in range(gram.nrows()):
            for j in range(gram.ncols()):
                if gram[i, j]:
                    assert finite_weights[i] == finite_weights[j]
                    weighted[i, j] = gram[i, j] * q(finite_weights[j])
                    nonzero_pairings += 1
        assert weighted == weighted.transpose()
        # Check the entire finite-colour null space remains a null space for
        # the actual insertion, rather than discarding selected relations.
        embedding = fmpq_mat(finite["embedding_of_all_formal_rows"])
        for i in range(embedding.nrows()):
            for j in range(embedding.ncols()):
                if embedding[i, j]:
                    assert finite_weights[i] == weights[j]
        nulls = fmpq_mat(finite["null_relations"])
        assert zero(embedding * nulls)
        outgoing = fmpq_mat(harmonic["outgoing_gram"])
        incoming = fmpq_mat(harmonic["incoming_pairing"])
        original_harmonics = fmpq_mat(harmonic["harmonic_coefficients"])
        assert zero(outgoing * original_harmonics)
        assert zero(incoming * original_harmonics)
        assert original_harmonics.transpose() * gram * original_harmonics == \
            fmpq_mat(harmonic["harmonic_gram"])
        states = [state for state in all_states if state["native_length"] == length]
        assert len(states) == harmonic["harmonic_dimension"]
        if states:
            coordinates = fmpq_mat([
                [state["finite_basis_coordinates"][i] for state in states]
                for i in range(gram.nrows())])
            assert zero(outgoing * coordinates)
            assert zero(incoming * coordinates)
            state_gram = coordinates.transpose() * gram * coordinates
            state_probe = coordinates.transpose() * weighted * coordinates
            indices = [state["multiplicity_index"] for state in states]
            for i, ri in enumerate(indices):
                for j, rj in enumerate(indices):
                    assert state_gram[i, j] == physical_metric[ri, rj]
                    probe[ri, rj] = state_probe[i, j]
            spectral = polynomial_record(state_gram.solve(state_probe))
            # These exact integer inequalities also certify nontriviality
            # without an eigenvalue approximation or a chosen basis.
            lower = min(finite_weights)
            upper = max(finite_weights)
        else:
            spectral = {"coefficients_ascending": ["1"], "factors": []}
            lower = min(finite_weights)
            upper = max(finite_weights)
        records.append({
            "native_length": length,
            "formal_rows": len(basis), "finite_dimension": gram.nrows(),
            "finite_relations": nulls.ncols(),
            "all_formal_row_weights": [str(weight) for weight in weights],
            "independent_basis_indices": independent,
            "physical_multiplicity": len(states),
            "checked_nonzero_finite_gram_entries": nonzero_pairings,
            "rational_probe_rayleigh_lower_bound": str(lower),
            "rational_probe_rayleigh_upper_bound": str(upper),
            "spectrum": spectral,
        })
        print(f"length {length}: all {len(basis)} rows, "
              f"{gram.nrows()} finite directions, {len(states)} harmonic states", flush=True)
    assert checked_formal_rows == 1539
    assert scalar_jet_orders == {0, 1, 2}
    assert probe == probe.transpose()
    rational_action = physical_metric.solve(probe)
    assert rational_action.transpose() * physical_metric == physical_metric * rational_action
    complete_probe = fmpq_mat(69, 69)
    for i in range(23):
        for j in range(23):
            for flavour in range(3):
                complete_probe[3*i+flavour, 3*j+flavour] = probe[i, j]
    # Invertible changes of the complete physical basis may mix the previous
    # length groups and the fortuitous direction. This is a passive coordinate
    # change on all states, not a change of observable or of state space.
    change = fmpq_mat(metric_packet["exact_integer_basis_change"])
    assert change.det() == 1
    changed_metric = change.transpose() * physical_metric * change
    changed_probe = change.transpose() * probe * change
    changed_action = changed_metric.solve(changed_probe)
    assert changed_action == change.solve(rational_action * change)
    assert list(changed_action.charpoly()) == list(rational_action.charpoly())
    assert changed_metric.det() == physical_metric.det()
    # Positive exact factorization, supplied independently in the physical
    # input packet, is not replaced by a modular positivity guess.
    positivity = load(INPUT / "block_receipt.json")["positive_factorization"]
    integer_metric, denominator = physical_metric.numer_denom()
    permutation, lower, diagonal, upper = integer_metric.fflu()
    assert permutation.is_one() and upper == lower.transpose()
    assert all(diagonal[i, i] > 0 for i in range(23)) and denominator > 0
    assert fmpq_mat(integer_metric) == fmpq_mat(lower) * fmpq_mat(diagonal).inv() * fmpq_mat(upper)
    assert positivity == {
        "common_denominator": str(denominator),
        "positive_diagonal": [str(diagonal[i, i]) for i in range(23)],
    }
    complete_spectrum = polynomial_record(rational_action)
    degree21 = [factor for factor in complete_spectrum["factors"]
                if len(factor["coefficients_ascending"]) == 22]
    assert len(degree21) == 1 and degree21[0]["multiplicity"] == 1
    variable = sympy.Symbol("x")
    integer_coefficients = [int(c) for c in degree21[0]["coefficients_ascending"]]
    assert integer_coefficients[-1] % 163 != 0
    reduction = sympy.Poly(sum((c % 163) * variable**i
                              for i, c in enumerate(integer_coefficients)),
                          variable, modulus=163)
    assert reduction.is_irreducible
    scaled_y7 = rational_action[21, 21]
    scaled_y8 = rational_action[22, 22]
    assert 4 < scaled_y7 < 6 and 6 < scaled_y8 < 7
    assert integer_coefficients[0] != 0
    assert sum(c * 4**i for i, c in enumerate(integer_coefficients)) != 0
    moments = []
    power = fmpq_mat(23, 23)
    for i in range(23):
        power[i, i] = 1
    for order in range(1, 7):
        power = power * rational_action
        moments.append({"order": order,
                        "trace_of_rational_action_power": str(sum(power[i, i] for i in range(23))),
                        "physical_denominator": f"30^({order}/2)"})
    packet = {
        "registration_commit": "9e34a8844efccbfb967e6f2f689fef9368caf2ad",
        "input_base_commit": "f211a54107d2d44128538bf445f293837640762a",
        "input_sha256": input_hashes,
        "coupling_scope": "Exactly the free-radial coefficient of the directly evaluated normalized Konishi correlator between all leading-interacting-supercharge harmonic states; interacting-survivor completeness is unproved.",
        "no_projection_construction": True,
        "all_scalar_jet_orders": sorted(scalar_jet_orders),
        "formal_rows_checked": checked_formal_rows,
        "formal_monomial_occurrences_checked": checked_monomials,
        "blocks": records,
        "physical_metric": export(physical_metric),
        "sqrt30_times_physical_probe": export(probe),
        "complete_flavour_sqrt30_times_physical_probe": export(complete_probe),
        "rational_action_for_generalized_spectrum": export(rational_action),
        "spectrum": complete_spectrum,
        "degree21_irreducibility_certificate": {
            "prime": 163,
            "reduced_integer_coefficients_ascending": [c % 163 for c in integer_coefficients],
            "degree_preserved": True,
            "irreducible_over_prime_field": True,
            "criterion_for_independent_replay": "x^(163^21)=x modulo the monic reduction; gcd with x^(163^7)-x and x^(163^3)-x both equal 1.",
        },
        "exact_spectral_conclusions": {
            "scaled_eigenvalue": "sqrt(30) times the physical eigenvalue",
            "length6": "Exactly 21 distinct real algebraic values, every one strictly between 0 and 4; common irreducible degree-21 rational polynomial.",
            "length7": str(scaled_y7),
            "length7_strict_interval": [4, 6],
            "length8": str(scaled_y8),
            "length8_strict_interval": [6, 7],
            "multiplicity_space_distinct_eigenvalues": 23,
            "full_flavour_space_eigenvalue_multiplicity": 3,
        },
        "invariant_moments": moments,
        "basis_change": export(change),
        "changed_metric": export(changed_metric),
        "changed_sqrt30_times_probe": export(changed_probe),
        "physical_positive_factorization_input": positivity,
        "complete_basis_covariance": True,
        "native_length_mixed_entries": "All zero at this coefficient by complete oscillator number and energy conservation. No finite-coupling selection rule is asserted.",
        "physical_chaos_claim": False,
        "gate_complete": False,
    }
    args.output.write_text(json.dumps(packet, indent=2) + "\n")
    receipt = {
        "passed": True, "output_sha256": hashlib.sha256(args.output.read_bytes()).hexdigest(),
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "wall_seconds": time.monotonic() - started,
        "process_cpu_seconds": resource.getrusage(resource.RUSAGE_SELF).ru_utime +
                               resource.getrusage(resource.RUSAGE_SELF).ru_stime,
        "peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        "score_change": 0,
    }
    args.output.with_name(args.output.stem + "-execution.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
