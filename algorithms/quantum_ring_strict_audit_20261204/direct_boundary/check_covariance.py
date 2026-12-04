"""Exact flavour covariance and generator-polynomial highest-weight controls."""
from collections import Counter
from pathlib import Path
import json
import sys
import time

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import marked_product_audit as marked
from full_extremal import action
from sp3_omega_products import raising


def main():
    before = time.monotonic()
    marked.settings()
    polynomial, reconstruction = marked.reconstruct()
    recipes = marked.recipe_rows(reconstruction)
    recipe_raising = Counter()
    for factors, coefficient in recipes:
        for key, value in raising(factors).items():
            recipe_raising[key] += coefficient * value
    recipe_raising = marked.clean(recipe_raising)
    counts = [sum(key[0] == axis for key in recipe_raising) for axis in range(3)]
    print("Generator-polynomial raising (spin,E1,E2):", counts, flush=True)

    # Tr(gamma_2^2), and its analogous gamma_3^2 component with theta_1
    # outside derivative, in the archived eight-entry graviton recipe format.
    factors = ((0, 0, 0, 2, 0, 0, 0, 0), (0, 0, 0, 0, 2, 0, 0, 1))
    left, right = [marked.trace_factor(factor) for factor in factors]
    direct = marked.marked(left, right)
    assert direct, "The covariance control must contain a nonzero marked correction."
    covariance = []
    for row, column in ((0, 1), (1, 2)):
        raised = action(direct, row, column)
        raised_left = action(left, row, column)
        raised_right = action(right, row, column)
        left_term = marked.marked(raised_left, right)
        right_term = marked.marked(left, raised_right)
        expected = Counter(left_term)
        expected.update(right_term)
        expected = marked.clean(expected)
        assert raised == expected, (row, column, "Full flavour covariance failure")
        assert raised, "Both simple-root controls must be nontrivial."
        covariance.append({
            "root": [row, column],
            "raising_direct_terms": len(raised),
            "marked_raising_left_terms": len(left_term),
            "marked_raising_right_terms": len(right_term),
            "full_rational_residual_terms": 0,
        })
    receipt = {
        "field": "Q",
        "normalization": "unchanged native letters, raising action, and marked contraction",
        "graviton_monomials": len(recipes),
        "generator_polynomial_raising_terms_spin_E1_E2": counts,
        "generator_polynomial_is_highest_weight": not recipe_raising,
        "binary_control_factors": factors,
        "binary_control_marked_terms": len(direct),
        "covariance_controls": covariance,
        "elapsed_seconds": time.monotonic() - before,
    }
    (HERE / "covariance_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2), flush=True)


if __name__ == "__main__":
    main()
