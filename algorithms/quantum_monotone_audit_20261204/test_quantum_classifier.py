#!/usr/bin/env python3
"""Meaningful exact algebra tests; no claim of physical data completeness."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import time
import unittest

import sympy

from quantum_classifier import InputError, classify


def matrix(rows, cols, entries):
    return {"rows": rows, "cols": cols, "entries": entries}


def empty_incoming(dimension):
    return matrix(dimension, 0, [[] for _ in range(dimension)])


def zero_outgoing(dimension):
    return matrix(0, dimension, [])


def classify_vectors(products, candidate=None, complete=True):
    dimension = products["rows"]
    return classify(empty_incoming(dimension), zero_outgoing(dimension), products,
                    product_list_complete=complete, chain_complex_complete=True,
                    candidate=candidate)


class QuantumClassifierTests(unittest.TestCase):
    def test_hidden_quantum_product_is_recovered_after_localization(self):
        result = classify_vectors(matrix(2, 2, [[1, 0], [0, "hbar"]]), matrix(2, 1, [[0], [1]]))
        self.assertEqual(result["cohomology_dimension"], 2)
        self.assertEqual(result["quantum_monotone_dimension"], 2)
        self.assertEqual(result["quantum_fortuitous_dimension"], 0)
        self.assertEqual(result["candidate_classification"], "monotone")

    def test_same_classical_product_data_do_not_fix_quantum_fortuity(self):
        result = classify_vectors(matrix(2, 2, [[1, 0], [0, 0]]), matrix(2, 1, [[0], [1]]))
        self.assertEqual(result["quantum_monotone_dimension"], 1)
        self.assertEqual(result["quantum_fortuitous_dimension"], 1)
        self.assertEqual(result["candidate_classification"], "fortuitous")

    def test_hbar_torsion_becomes_zero(self):
        result = classify(matrix(1, 1, [["hbar"]]), zero_outgoing(1), empty_incoming(1),
                          product_list_complete=True, chain_complex_complete=True,
                          candidate=matrix(1, 1, [[1]]))
        self.assertEqual(result["cohomology_dimension"], 0)
        self.assertEqual(result["candidate_classification"], "zero")

    def test_boundary_shift_does_not_change_membership(self):
        common = dict(incoming=matrix(3, 1, [[0], [0], [1]]), outgoing=zero_outgoing(3),
                      products=matrix(3, 1, [[1], [0], [0]]),
                      product_list_complete=True, chain_complex_complete=True)
        before = classify(**common, candidate=matrix(3, 1, [[1], [0], [0]]))
        after = classify(**common, candidate=matrix(3, 1, [[1], [0], ["7/hbar"]]))
        self.assertEqual(before["candidate_classification"], after["candidate_classification"])
        self.assertEqual(after["candidate_classification"], "monotone")
        self.assertEqual(after["cohomology_dimension"], 2)

    def test_product_basis_change_preserves_dimensions_and_membership(self):
        candidate = matrix(2, 1, [[0], [1]])
        before = classify_vectors(matrix(2, 2, [[1, 0], [0, "hbar"]]), candidate)
        after = classify_vectors(matrix(2, 2, [[1, 2], ["hbar", "3*hbar"]]), candidate)
        for key in ("quantum_monotone_dimension", "quantum_fortuitous_dimension", "candidate_classification"):
            self.assertEqual(before[key], after[key])

    def test_product_boundary_shift_preserves_image(self):
        common = dict(incoming=matrix(3, 1, [[0], [0], [1]]), outgoing=zero_outgoing(3),
                      product_list_complete=True, chain_complex_complete=True,
                      candidate=matrix(3, 1, [[1], [0], [0]]))
        result = classify(**common, products=matrix(3, 1, [[1], [0], ["hbar**-2"]]))
        self.assertEqual(result["supplied_product_image_dimension_in_cohomology"], 1)
        self.assertEqual(result["candidate_classification"], "monotone")

    def test_mixed_class_is_a_nonzero_quotient_coset(self):
        products = matrix(2, 1, [[1], [0]])
        pure = classify_vectors(products, matrix(2, 1, [[0], [1]]))
        mixed = classify_vectors(products, matrix(2, 1, [[1], [1]]))
        difference = classify_vectors(products, matrix(2, 1, [[1], [0]]))
        self.assertEqual(pure["candidate_classification"], "fortuitous")
        self.assertEqual(mixed["candidate_classification"], "fortuitous")
        self.assertEqual(difference["candidate_classification"], "monotone")
        self.assertFalse(mixed["pure_orthogonal_fortuitous_representative_decided"])

    def test_incomplete_products_prevent_false_fortuity(self):
        result = classify_vectors(matrix(2, 1, [[1], [0]]), matrix(2, 1, [[0], [1]]), complete=False)
        self.assertEqual(result["candidate_classification"], "undetermined")
        self.assertIsNone(result["quantum_fortuitous_dimension"])
        self.assertEqual(result["quantum_fortuitous_dimension_bounds"], {"lower": 0, "upper": 1})
        self.assertEqual(result["quantum_monotone_dimension_bounds"], {"lower": 1, "upper": 2})

    def test_incomplete_products_can_still_prove_membership(self):
        result = classify_vectors(matrix(2, 1, [[1], [0]]), matrix(2, 1, [["1/hbar"], [0]]), complete=False)
        self.assertEqual(result["candidate_classification"], "monotone")

    def test_spanning_entire_cohomology_forces_zero_quotient(self):
        result = classify_vectors(matrix(2, 2, [[1, 0], [0, "hbar"]]), complete=False)
        self.assertTrue(result["dimensions_determined"])
        self.assertEqual(result["quantum_fortuitous_dimension"], 0)
        self.assertEqual(result["quantum_fortuitous_dimension_bounds"], {"lower": 0, "upper": 0})

    def test_nonclosed_product_rejected(self):
        with self.assertRaisesRegex(InputError, "product columns are not closed"):
            classify(empty_incoming(2), matrix(1, 2, [[1, 0]]), matrix(2, 1, [[1], [0]]),
                     product_list_complete=True, chain_complex_complete=True)

    def test_nonclosed_candidate_rejected(self):
        with self.assertRaisesRegex(InputError, "candidate is not closed"):
            classify(empty_incoming(2), matrix(1, 2, [[1, 0]]), matrix(2, 1, [[0], [1]]),
                     product_list_complete=True, chain_complex_complete=True,
                     candidate=matrix(2, 1, [[1], [0]]))

    def test_noncomplex_rejected(self):
        with self.assertRaisesRegex(InputError, "complex condition"):
            classify(matrix(2, 1, [[1], [0]]), matrix(1, 2, [[1, 0]]), empty_incoming(2),
                     product_list_complete=True, chain_complex_complete=True)

    def test_other_symbols_and_function_calls_rejected(self):
        for entry in ("x", "sqrt(hbar)", "__import__('os')", "hbar**hbar", "hbar**(1/2)"):
            with self.subTest(entry=entry), self.assertRaises(InputError):
                classify_vectors(matrix(1, 1, [[entry]]))

    def test_floats_and_booleans_rejected(self):
        for entry in (0.5, True, "0.5", "1e-3", "True"):
            with self.subTest(entry=entry), self.assertRaises(InputError):
                classify_vectors(matrix(1, 1, [[entry]]))

    def test_rational_functions_are_exact(self):
        result = classify_vectors(matrix(2, 2, [["1/(1+hbar)", 0], [0, "hbar/(1-hbar)"]]),
                                  matrix(2, 1, [["1/112"], [1]]))
        self.assertEqual(result["quantum_monotone_dimension"], 2)
        self.assertEqual(result["candidate_classification"], "monotone")

    def test_exact_rational_cancellation_checks_nilpotency(self):
        result = classify(matrix(2, 1, [[1], [1]]),
                          matrix(1, 2, [["(hbar+hbar**2)/(1+hbar)", "-hbar"]]),
                          matrix(2, 1, [[1], [1]]),
                          product_list_complete=True, chain_complex_complete=True)
        self.assertEqual(result["cohomology_dimension"], 0)

    def test_explicit_zero_column_shapes(self):
        result = classify_vectors(empty_incoming(3))
        self.assertEqual(result["cohomology_dimension"], 3)
        self.assertEqual(result["quantum_fortuitous_dimension"], 3)

    def test_empty_middle_space(self):
        result = classify(matrix(0, 2, []), matrix(3, 0, [[], [], []]), matrix(0, 0, []),
                          product_list_complete=True, chain_complex_complete=True,
                          candidate=matrix(0, 1, []))
        self.assertEqual(result["cohomology_dimension"], 0)
        self.assertEqual(result["candidate_classification"], "zero")

    def test_matrix_shape_mismatch_rejected(self):
        with self.assertRaises(InputError):
            classify(empty_incoming(2), zero_outgoing(3), empty_incoming(2),
                     product_list_complete=True, chain_complex_complete=True)
        with self.assertRaises(InputError):
            classify_vectors(matrix(2, 0, []))

    def test_incomplete_chain_cannot_claim_full_cohomology(self):
        with self.assertRaisesRegex(InputError, "complete_chain|chain_complex_complete"):
            classify(empty_incoming(1), zero_outgoing(1), empty_incoming(1),
                     product_list_complete=True, chain_complex_complete=False)

    def test_zero_denominator_rejected(self):
        for entry in ("1/0", "0**-1", "1/(hbar-hbar)"):
            with self.subTest(entry=entry), self.assertRaises(InputError):
                classify_vectors(matrix(1, 1, [[entry]]))

    def test_algebraically_zero_denominator_rejected(self):
        with self.assertRaises(InputError):
            classify_vectors(matrix(1, 1, [["1/((hbar**2-1)/(hbar-1)-(hbar+1))"]]))

    def test_algebraically_zero_base_negative_power_rejected(self):
        with self.assertRaises(InputError):
            classify_vectors(matrix(1, 1, [["((hbar**2-1)/(hbar-1)-(hbar+1))**-1"]]))


def run_with_receipt():
    started = time.monotonic()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(QuantumClassifierTests)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    root = Path(__file__).resolve().parent
    receipt = {
        "kind": "exact linear algebra self-test, not a physics cochain replay",
        "sympy_version": sympy.__version__,
        "tests_run": result.testsRun,
        "failures": len(result.failures),
        "errors": len(result.errors),
        "successful": result.wasSuccessful(),
        "elapsed_seconds": time.monotonic() - started,
        "sources": {name: hashlib.sha256((root / name).read_bytes()).hexdigest()
                    for name in ("quantum_classifier.py", "test_quantum_classifier.py")},
    }
    (root / "quantum_classifier_selftest.json").write_text(json.dumps(receipt, indent=2) + "\n")
    raise SystemExit(0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    run_with_receipt()
