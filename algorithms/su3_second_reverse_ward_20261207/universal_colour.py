"""Independently certify faithful sl3 evaluation of the Ward colour graphs.

Only exact matrix units, rational arithmetic and associative commutators are
used. No production structure constants or Ward residuals are imported.
"""
import argparse
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path


def plus(left, right, factor=1):
    return tuple(a + factor * b for a, b in zip(left, right))


def multiply(left, right, size):
    return tuple(sum(left[size * i + k] * right[size * k + j]
                     for k in range(size))
                 for i in range(size) for j in range(size))


def trace(matrix, size):
    return sum(matrix[size * i + i] for i in range(size))


def commutator(left, right, size=3):
    return plus(multiply(left, right, size), multiply(right, left, size), -1)


def determinant(rows):
    work = [[Fraction(x) for x in row] for row in rows]
    value = Fraction(1)
    for column in range(len(work)):
        pivot = next((r for r in range(column, len(work)) if work[r][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[pivot], work[column] = work[column], work[pivot]
            value = -value
        entry = work[column][column]
        value *= entry
        for r in range(column + 1, len(work)):
            factor = work[r][column] / entry
            for c in range(column + 1, len(work)):
                work[r][c] -= factor * work[column][c]
            work[r][column] = 0
    return value


def solve(columns, target):
    """Solve and verify the full rectangular rational system."""
    size = len(columns)
    rows = [[Fraction(column[i]) for column in columns] + [Fraction(target[i])]
            for i in range(len(target))]
    pivots = []
    active = 0
    for column in range(size):
        pivot = next((r for r in range(active, len(rows)) if rows[r][column]), None)
        if pivot is None:
            continue
        rows[active], rows[pivot] = rows[pivot], rows[active]
        factor = rows[active][column]
        rows[active] = [x / factor for x in rows[active]]
        for r in range(len(rows)):
            if r != active and rows[r][column]:
                factor = rows[r][column]
                rows[r] = [x - factor * y for x, y in zip(rows[r], rows[active])]
        pivots.append(column)
        active += 1
    if pivots != list(range(size)):
        raise ArithmeticError("The rooted colour trees are dependent")
    if any(not any(row[:-1]) and row[-1] for row in rows):
        raise ArithmeticError("A trivalent tree is outside the Jacobi span")
    answer = [rows[r][-1] for r in range(size)]
    if any(sum(answer[j] * columns[j][i] for j in range(size)) != target[i]
           for i in range(len(target))):
        raise ArithmeticError("Incomplete rooted-tree reduction")
    return answer


def tree_words(tree):
    if isinstance(tree, int):
        return {(tree,): 1}
    left, right = map(tree_words, tree)
    result = {}
    for a, x in left.items():
        for b, y in right.items():
            for word, sign in ((a + b, 1), (b + a, -1)):
                result[word] = result.get(word, 0) + sign * x * y
    return {word: value for word, value in result.items() if value}


def trees(labels):
    """All unordered rooted binary trees, with a fixed orientation."""
    if len(labels) == 1:
        return [labels[0]]
    result = []
    for count in range(1, len(labels)):
        for subset in combinations(labels[1:], count - 1):
            left = (labels[0],) + subset
            right = tuple(i for i in labels if i not in left)
            for first in trees(left):
                for second in trees(right):
                    result.append((first, second))
    return result


def basis_matrices():
    units = [(i, j) for i in range(3) for j in range(3) if i != j]
    basis = []
    for i, j in units:
        matrix = [0] * 9
        matrix[3 * i + j] = 1
        basis.append(tuple(matrix))
    basis.extend(((1, 0, 0, 0, -1, 0, 0, 0, 0),
                  (0, 0, 0, 0, 1, 0, 0, 0, -1)))
    return units, basis


def calculate():
    units, basis = basis_matrices()
    orders = list(permutations(range(3)))
    rooted = [(a, (b, (c, 3))) for a, b, c in orders]
    words = list(permutations(range(4)))
    columns = [[tree_words(tree).get(word, 0) for word in words] for tree in rooted]
    all_trees = trees(tuple(range(4)))
    if len(all_trees) != 15:
        raise ArithmeticError("Incomplete labelled trivalent-tree inventory")
    reductions = []
    for tree in all_trees:
        expansion = tree_words(tree)
        values = solve(columns, [expansion.get(word, 0) for word in words])
        reductions.append({"rooted_tree": tree, "basis_coefficients": [str(x) for x in values]})

    # These six probes were selected by exact elimination. The final verifier
    # reconstructs every entry directly from the declared defining matrices.
    probes = [(0, 0, 2, 2, 6), (0, 0, 2, 3, 4), (0, 0, 2, 6, 2),
              (0, 1, 2, 2, 5), (0, 2, 0, 2, 6), (0, 2, 0, 3, 4)]
    matrix = []
    for probe in probes:
        row = []
        for order in orders:
            value = basis[probe[3]]
            for index in reversed(order):
                value = commutator(basis[probe[index]], value)
            row.append(trace(multiply(basis[probe[4]], value, 3), 3))
        matrix.append(row)
    minor = determinant(matrix)
    if minor != 128:
        raise ArithmeticError("The five-leg colour faithfulness minor changed")

    metric = [[trace(multiply(x, y, 3), 3) for y in basis] for x in basis]
    bracket = []
    adjoint = []
    for a in basis:
        row = []
        for b in basis:
            value = commutator(a, b)
            coordinates = [value[3 * i + j] for i, j in units] + [value[0], -value[8]]
            rebuilt = tuple(sum(v * basis[k][j] for k, v in enumerate(coordinates)) for j in range(9))
            if rebuilt != value:
                raise ArithmeticError("A literal matrix commutator is not reconstructed")
            row.append(coordinates)
        bracket.append(row)
        adjoint.append(tuple(row[b][a] for a in range(8) for b in range(8)))
    killing = [[trace(multiply(a, b, 8), 8) for b in adjoint] for a in adjoint]
    if killing != [[6 * x for x in row] for row in metric]:
        raise ArithmeticError("The declared trace metric does not reproduce the Killing form")
    nonzero = None
    for a, b, c in product(range(8), repeat=3):
        value = trace(multiply(multiply(adjoint[a], adjoint[b], 8), adjoint[c], 8), 8)
        twice = sum(killing[a][k] * bracket[b][c][k] for k in range(8))
        if 2 * value != twice:
            raise ArithmeticError("The one-loop colour identity failed")
        if value and nonzero is None:
            nonzero = {"colour_tuple": [a, b, c], "adjoint_triangle": value,
                       "killing_bracket": twice}
    if nonzero != {"colour_tuple": [0, 2, 6], "adjoint_triangle": 6, "killing_bracket": 12}:
        raise ArithmeticError("The three-leg loop faithfulness witness changed")

    return {
        "schema": "reverse-ward-universal-colour-v1",
        "arithmetic": "integers and exact rational Gaussian elimination",
        "metric": "Tr_3(A B); no source or supercharge rescaling",
        "basis": ["E01", "E02", "E10", "E12", "E20", "E21", "E00-E11", "E11-E22"],
        "basis_matrices": [list(x) for x in basis],
        "tree": {
            "trivalent_vertices": 3, "external_legs": 5,
            "rooted_tree_inventory": 15, "multilinear_associative_coordinates": 24,
            "basis_definition": "Tr_3(x4 [x_pi0,[x_pi1,[x_pi2,x3]]])",
            "basis_permutations": orders, "all_tree_reductions": reductions,
            "colour_probes": probes, "evaluation_matrix": matrix,
            "determinant": str(minor), "rank": 6,
            "reduction_coordinate_checks": 15 * 24,
        },
        "loop": {
            "trivalent_vertices": 3, "external_legs": 3,
            "killing_to_defining_trace_factor": 6,
            "killing_matrix_entry_checks": 64,
            "triangle_checks": 512,
            "identity": "2 Tr_ad(ad(A) ad(B) ad(C)) = Killing(A,[B,C])",
            "nonzero_witness": nonzero,
        },
        "independence": "Literal 3-by-3 and 8-by-8 matrices; no production colour tensors or Ward residuals imported.",
        "scope": "Faithfulness of the complete connected colour-graph spaces only. The full jet-coefficient Ward replay and its finite Taylor-slot bound remain separate mandatory inputs.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate()
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2) + "\n")
    else:
        # A JSON round trip puts all tuple-valued declared coordinates in the
        # same canonical container form as the on-disk certificate.
        if json.loads(json.dumps(result)) != json.loads(args.verify.read_text()):
            raise ArithmeticError("The independent colour certificate differs")
    print(json.dumps({"tree_determinant": result["tree"]["determinant"],
                      "tree_coordinate_checks": result["tree"]["reduction_coordinate_checks"],
                      "loop_checks": result["loop"]["triangle_checks"]}))
