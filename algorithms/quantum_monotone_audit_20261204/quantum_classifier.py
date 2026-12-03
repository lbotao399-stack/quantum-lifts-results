#!/usr/bin/env python3
"""Exact finite-matrix classifier for a specified quantum product image.

This is linear algebra, not a physics enumeration engine. The caller must supply
the complete three adjacent chain spaces, their differentials, and genuine
closed product columns. The caller alone supplies the product-list completeness
assertion. This program neither constructs those data nor certifies that the
chosen protected-product prescription is physically correct.

Coefficients are rational functions in the one symbol ``hbar``, over QQ. For
such entries ranks over QQ(hbar) and over QQ((hbar)) agree by field extension.
The calculation therefore discards hbar-torsion and computes generic quantum
cohomology, not the lattice of power-series representatives.

Every matrix is explicitly shaped as
    {"rows": nonnegative_integer, "cols": nonnegative_integer,
     "entries": [[entry, ...], ...]}.
In particular a matrix with two rows and no columns has entries [[], []].
Entries are integers or strings containing only exact integer arithmetic,
the symbol hbar, parentheses, and integer powers written using **.

The incoming matrix has shape (middle_dimension, previous_dimension), the
outgoing matrix (next_dimension, middle_dimension), and the product matrix
(middle_dimension, number_of_products). An optional candidate has one column.

For a complete product list, candidate label ``fortuitous`` means a nonzero
class in the vector-space quotient by the product image. It does not assert
a canonical decomposition or that the representative is orthogonal to all
monotone states. With an incomplete list, nonmembership is ``undetermined``.
"""
from __future__ import annotations

import argparse
import ast
import json
from pathlib import Path
from typing import Any, Mapping

import sympy
from sympy.polys.matrices import DomainMatrix


HBAR = sympy.Symbol("hbar")
FIELD = sympy.QQ.frac_field(HBAR)


class InputError(ValueError):
    """A proposed exact finite complex or matrix specification is invalid."""


def _evaluate_arithmetic(node: ast.AST) -> sympy.Expr:
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return sympy.Integer(node.value)
    if isinstance(node, ast.Name) and node.id == "hbar":
        return HBAR
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = _evaluate_arithmetic(node.operand)
        return value if isinstance(node.op, ast.UAdd) else -value
    if isinstance(node, ast.BinOp):
        left = _evaluate_arithmetic(node.left)
        right = _evaluate_arithmetic(node.right)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.Div):
            if right == 0:
                raise InputError("Division by zero in an entry.")
            return left / right
        if isinstance(node.op, ast.Pow):
            if right.free_symbols or right.is_Integer is not True:
                raise InputError("Only integer powers are allowed.")
            if left == 0 and right < 0:
                raise InputError("A negative power of zero is undefined.")
            return left ** right
    raise InputError("Entries allow only integers, hbar, +, -, *, / and integer ** powers; floats, calls and other symbols are forbidden.")


def exact_entry(value: Any) -> sympy.Expr:
    """Parse an entry without eval/sympify on user-controlled strings."""
    if type(value) is int:
        expr = sympy.Integer(value)
    elif isinstance(value, str):
        try:
            expr = _evaluate_arithmetic(ast.parse(value.strip(), mode="eval").body)
        except (SyntaxError, RecursionError, ZeroDivisionError) as exc:
            raise InputError("Invalid exact arithmetic entry.") from exc
    else:
        raise InputError("Every entry must be an integer or an exact arithmetic string; floats and booleans are forbidden.")
    try:
        return FIELD.to_sympy(FIELD.from_sympy(expr))
    except (sympy.polys.polyerrors.CoercionFailed, ValueError, TypeError, ZeroDivisionError) as exc:
        raise InputError("Entry is not a rational function over QQ(hbar).") from exc


def exact_matrix(spec: Mapping[str, Any], name: str) -> DomainMatrix:
    if not isinstance(spec, Mapping) or set(spec) != {"rows", "cols", "entries"}:
        raise InputError(f"{name}: specify exactly rows, cols and entries.")
    rows, cols, entries = spec["rows"], spec["cols"], spec["entries"]
    if type(rows) is not int or type(cols) is not int or rows < 0 or cols < 0:
        raise InputError(f"{name}: rows and cols must be nonnegative integers.")
    if not isinstance(entries, list) or len(entries) != rows:
        raise InputError(f"{name}: entries must contain exactly {rows} rows.")
    if any(not isinstance(row, list) or len(row) != cols for row in entries):
        raise InputError(f"{name}: each row must contain exactly {cols} entries.")
    values = [exact_entry(value) for row in entries for value in row]
    matrix = sympy.Matrix(rows, cols, values)
    return DomainMatrix.from_Matrix(matrix).convert_to(FIELD)


def classify(
    incoming: Mapping[str, Any],
    outgoing: Mapping[str, Any],
    products: Mapping[str, Any],
    *,
    product_list_complete: bool,
    chain_complex_complete: bool,
    candidate: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute exact image membership and dimensions in generic cohomology.

    ``chain_complex_complete=True`` is a required caller assertion, never a
    conclusion inferred by this program. Incomplete product lists are allowed
    but give only bounds for the full protected-product image and quotient.
    """
    if type(chain_complex_complete) is not bool or not chain_complex_complete:
        raise InputError("The caller must explicitly assert chain_complex_complete=True; incomplete chain data cannot determine full cohomology here.")
    if type(product_list_complete) is not bool:
        raise InputError("product_list_complete must be an explicit boolean assertion.")
    incoming_matrix = exact_matrix(incoming, "incoming")
    outgoing_matrix = exact_matrix(outgoing, "outgoing")
    product_matrix = exact_matrix(products, "products")
    middle_dimension = incoming_matrix.shape[0]
    if outgoing_matrix.shape[1] != middle_dimension:
        raise InputError("outgoing.cols must equal incoming.rows.")
    if product_matrix.shape[0] != middle_dimension:
        raise InputError("products.rows must equal incoming.rows.")
    if not (outgoing_matrix * incoming_matrix).is_zero_matrix:
        raise InputError("The complex condition outgoing * incoming = 0 fails exactly.")
    if not (outgoing_matrix * product_matrix).is_zero_matrix:
        raise InputError("Some supplied product columns are not closed: outgoing * products != 0.")

    incoming_rank = incoming_matrix.rank()
    outgoing_rank = outgoing_matrix.rank()
    boundaries_and_products = incoming_matrix.hstack(product_matrix)
    combined_rank = boundaries_and_products.rank()
    cohomology_dimension = middle_dimension - incoming_rank - outgoing_rank
    known_product_dimension = combined_rank - incoming_rank
    assert 0 <= known_product_dimension <= cohomology_dimension
    dimensions_determined = product_list_complete or known_product_dimension == cohomology_dimension
    quotient_upper_bound = cohomology_dimension - known_product_dimension
    result: dict[str, Any] = {
        "coefficient_field": "QQ(hbar)",
        "rank_extension": "The same ranks hold over QQ((hbar)) for the supplied rational-function matrices.",
        "scope": "generic cohomology after inverting hbar; not a regular power-series lattice",
        "chain_complex_complete_asserted_by_caller": True,
        "product_list_complete_asserted_by_caller": product_list_complete,
        "assumptions_not_verified_by_this_program": [
            "The supplied adjacent chain spaces and differential matrices are complete for the intended physical charge sector.",
            "Each product column is an actual protected quantum product under the fixed intended prescription, not merely an arbitrary closed vector.",
            "If product_list_complete is true, the supplied columns span the entire intended protected-product image modulo boundaries.",
        ],
        "middle_dimension": middle_dimension,
        "incoming_rank": incoming_rank,
        "outgoing_rank": outgoing_rank,
        "cohomology_dimension": cohomology_dimension,
        "boundaries_plus_supplied_products_rank": combined_rank,
        "supplied_product_image_dimension_in_cohomology": known_product_dimension,
        "quantum_monotone_dimension": known_product_dimension if dimensions_determined else None,
        "quantum_monotone_dimension_bounds": {
            "lower": known_product_dimension,
            "upper": known_product_dimension if product_list_complete else cohomology_dimension,
        },
        "quantum_fortuitous_dimension": quotient_upper_bound if dimensions_determined else None,
        "quantum_fortuitous_dimension_bounds": {
            "lower": quotient_upper_bound if product_list_complete else 0,
            "upper": quotient_upper_bound,
        },
        "dimensions_determined": dimensions_determined,
        "candidate_classification": None,
        "candidate_classification_meaning": None,
        "pure_orthogonal_fortuitous_representative_decided": False,
    }
    if candidate is not None:
        candidate_matrix = exact_matrix(candidate, "candidate")
        if candidate_matrix.shape != (middle_dimension, 1):
            raise InputError("candidate must have middle_dimension rows and exactly one column.")
        if not (outgoing_matrix * candidate_matrix).is_zero_matrix:
            raise InputError("The candidate is not closed: outgoing * candidate != 0.")
        rank_with_boundaries = incoming_matrix.hstack(candidate_matrix).rank()
        rank_with_products = boundaries_and_products.hstack(candidate_matrix).rank()
        result["boundaries_plus_candidate_rank"] = rank_with_boundaries
        result["boundaries_plus_products_plus_candidate_rank"] = rank_with_products
        if rank_with_boundaries == incoming_rank:
            label = "zero"
            meaning = "The candidate is a boundary over QQ(hbar); this includes classes killed by a power of hbar in regular cohomology."
        elif rank_with_products == combined_rank:
            label = "monotone"
            meaning = "The nonzero candidate class belongs to the supplied protected-product image; additional products cannot change this membership."
        elif product_list_complete:
            label = "fortuitous"
            meaning = "The candidate has a nonzero coset in full cohomology / protected-product image; a mixed representative also receives this label. No orthogonal splitting is asserted."
        else:
            label = "undetermined"
            meaning = "The candidate is nonzero and outside the supplied product span, but an omitted product may establish monotone membership."
        result["candidate_classification"] = label
        result["candidate_classification_meaning"] = meaning
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = json.loads(args.input.read_text())
    if not isinstance(payload, dict):
        raise InputError("Top-level input must be a JSON object.")
    allowed = {"incoming", "outgoing", "products", "candidate", "product_list_complete", "chain_complex_complete"}
    required = allowed - {"candidate"}
    if not required.issubset(payload) or not set(payload).issubset(allowed):
        raise InputError("Top-level fields must be incoming, outgoing, products, product_list_complete, chain_complex_complete, and optionally candidate.")
    result = classify(**payload)
    rendered = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
