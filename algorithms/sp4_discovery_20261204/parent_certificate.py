#!/usr/bin/env python3
"""Exact registered parent construction, central projection, and nonzero return.

No class or correction is supplied as input: the input is the newly generated
complete omega quotient.  The central projection fixes its cohomology class
and isolates its covariant tensor summand; it does not rescale the defining
trace or Taylor letters.  Product/translation exclusion is a separate proof.
"""
from __future__ import annotations

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import time

import casimir_omega as cm
from super_transport import apply

native, load, decode_rows, q_literal = cm.native, cm.load, cm.decode_rows, cm.q_literal


def clean(row):
    return {word: coefficient for word, coefficient in row.items() if coefficient}


def add(*terms):
    result = Counter()
    for coefficient, row in terms:
        cm.add_to(result, row, coefficient)
    return clean(result)


def weight_check(row, expected, length):
    assert row
    for word in row:
        assert sum(map(len, word)) == length
        weight = [0] * 5
        for trace in word:
            for a, b, theta in trace:
                weight[0] += a
                weight[1] += b
                for i in theta:
                    weight[2 + i] += 1
        assert weight == expected


def shortcut_casimir(row):
    # Every input has the same even highest weight (3,3;7,0,0).
    result = Counter({word: -77 * c for word, c in row.items()})
    for dotted in (0, 1):
        cm.add_to(result, apply(apply(row, 0, dotted, reverse=True), 0, dotted), -2)
    return clean(result)


def construct(workdir, outdir):
    start = time.monotonic_ns()
    workdir, outdir = Path(workdir), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    quotient = load(workdir / "quotient.json.gz")
    representatives = decode_rows(quotient["representatives"])
    assert len(representatives) == len(quotient["detectors"]) == 1
    source = representatives[0]
    weight_check(source, [3, 3, 7, 0, 0], 11)
    words = [native.decoded(word) for word in quotient["detector_coordinate_words"]]
    detector = {words[i]: Fraction(c) for i, c in quotient["detectors"][0]["coefficients"]}
    def pairing(row):
        return sum(detector.get(word, 0) * c for word, c in q_literal(row).items())
    assert pairing(source) == 1
    first = shortcut_casimir(source)
    assert first == cm.casimir(source)
    eigenvalue = pairing(first)
    assert eigenvalue == -37, ("Different actual tensor module; registered primitive audit must be reconsidered", eigenvalue)
    second = shortcut_casimir(first)
    projected = add((Fraction(1, 720), second), (Fraction(132, 720), first),
                    (Fraction(4235, 720), source))
    assert pairing(projected) == 1
    assert shortcut_casimir(projected) == {word: -37 * c for word, c in projected.items()}
    for i, j in ((0, 1), (2, 3), (3, 4)):
        assert not cm.unit(projected, i, j)
    print(json.dumps({"stage": "exact_central_projection", "source_terms": len(source),
                      "projected_terms": len(projected), "casimir": str(eigenvalue)}), flush=True)

    order = [(1, 0), (1, 1), (2, 0), (2, 1)]
    parent, steps = projected, []
    for flavour, dotted in order:
        changed = apply(parent, flavour, dotted)
        # Check the actual full-polynomial chain identity at every step.
        assert q_literal(changed) == {word: -c for word, c in apply(q_literal(parent), flavour, dotted).items()}
        parent = changed
        steps.append({"flavour_zero_based": flavour, "dotted_zero_based": dotted, "terms": len(parent)})
    weight_check(parent, [1, 1, 7, 2, 2], 11)
    highest_checks = []
    for i, j in [(0, 1), (2, 3), (3, 4)] + [(i, j) for i in (2, 3, 4) for j in (0, 1)]:
        residual = cm.unit(parent, i, j)
        assert not residual, ("Parent has a remaining exact highest-weight residual", i, j, len(residual))
        highest_checks.append([i, j])
    returned = parent
    for flavour, dotted in reversed(order):
        returned = apply(returned, flavour, dotted, reverse=True)
    return_pairing = pairing(returned)
    assert return_pairing != 0
    literal_return = returned == {word: return_pairing * c for word, c in projected.items()}
    # The complete dual proves the return even if a representative-level
    # equality is spoiled by a formal boundary; record the stronger equality
    # only when it is checked coefficient by coefficient.
    data = {"projected_omega": native.export_rows([projected]),
            "parent": native.export_rows([parent]), "returned_omega": native.export_rows([returned]),
            "parent_classical_residual": native.export_rows([q_literal(parent)]),
            "projection_coefficients": ["1/720", "132/720", "4235/720"],
            "projection_operators": ["C^2", "C", "identity"]}
    polynomial_hash = native.save_json(outdir / "parent_polynomials.json.gz", data)
    result = {"passed": True, "rank": 4, "group": "Sp(4)=USp(8)",
              "native_dotted_first_weight": [1, 1, 7, 2, 2],
              "native_flavour_first_weight": [7, 2, 2, 1, 1],
              "letter_length": 11, "total_Taylor_degree": 13, "physical_level": 28,
              "twice_energy": 26, "twice_J_left": 2, "twice_J_right": 0, "twice_R": [14, 4, 4],
              "domain_cardinality": 1, "selected_covariant_shape": [4, 4, 1, 1, 1, 1, 1],
              "actual_omega_Casimir": str(eigenvalue), "complete_25_term_Casimir_checked": True,
              "central_projection_preserves_class_pairing": "1",
              "registered_odd_steps": steps, "all_nine_parent_highest_equations": highest_checks,
              "return_detector_pairing": str(return_pairing),
              "literal_return_is_scalar_projected_omega": literal_return,
              "parent_terms": len(parent), "parent_formal_Q0_residual_terms": len(q_literal(parent)),
              "closure_argument": "Every registered linear Taylor substitution preserves the entire finite-colour trace ideal. The full polynomial Q0 anticommutator is checked at each of the four odd steps. The central Casimir is assembled from the independently checked Q0-equivariant units. The independently certified finite closure of omega therefore gives finite closure of the parent.",
              "nonexactness_and_fortuity_argument": "The reverse four registered chain maps preserve finite identities and formal cycles. Their nonzero complete omega dual pairing rules out any finite boundary and any stable closed lift of the parent.",
              "complete_product_and_descendant_quotient_decided_here": False,
              "quantum_or_physical_protection_claim": False,
              "input_quotient_sha256": native.sha256(workdir / "quotient.json.gz"),
              "parent_polynomials_sha256": polynomial_hash,
              "source_sha256": native.sha256(__file__), "casimir_source_sha256": native.sha256(cm.__file__),
              "wall_ns": time.monotonic_ns() - start}
    native.save_json(outdir / "parent_receipt.json", result)
    print(json.dumps(result, sort_keys=True), flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    construct(args.workdir, args.outdir)
