"""Independent exact checks of all fixed controls and every fallback.

The eight controls use integer matrix multiplication. Every fallback is also
replayed by separate Python integer dot products, without importing its
production certificate or integer-matrix kernel. The input generator and
binary64 eigensolver are the declared shared components.
"""
import base64
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import struct

from flint import fmpz_mat
import numpy as np


def require(condition, message):
    if not condition:
        raise ValueError(message)


def integer_matrix(array):
    ratios = [[float(value).as_integer_ratio() for value in row] for row in array]
    denominator = max(pair[1] for row in ratios for pair in row)
    return fmpz_mat([[numerator * (denominator // divisor) for numerator, divisor in row]
                     for row in ratios]), denominator


def maximum_absolute(matrix):
    return max(abs(int(matrix[row, column])) for row in range(matrix.nrows()) for column in range(matrix.ncols()))


def check_controls(result, plan, seeds, generate):
    checked = []
    symmetry = {}
    for kind in ("wigner", "poisson"):
        selected = [row for row in result["numerical_control_records"] if row["reference"] == kind]
        require([row["index"] for row in selected] == [0, 1, 2, 3], "Missing a prospectively selected control")
        for record in selected:
            matrix, digest, _ = generate(kind, seeds[kind][record["index"]], 128)
            require(digest == record["input_sha256"], "Control input changed")
            values, vectors = np.linalg.eigh(matrix)
            require([float(value).hex() for value in values] == record["eigenvalues_hex"], "Control eigensystem changed")
            coefficients, coefficient_denominator = integer_matrix(matrix)
            vector_integers, vector_denominator = integer_matrix(vectors)
            diagonal, eigenvalue_denominator = integer_matrix(np.diag(values))
            denominator = max(coefficient_denominator, eigenvalue_denominator)
            residual = ((coefficients * vector_integers) * (denominator // coefficient_denominator)
                        - (vector_integers * diagonal) * (denominator // eigenvalue_denominator))
            orthogonality = (vector_integers.transpose() * vector_integers
                             - fmpz_mat(np.eye(128, dtype=int).tolist()) * vector_denominator ** 2)
            residual_maximum = Fraction(maximum_absolute(residual), denominator * vector_denominator)
            orthogonality_maximum = Fraction(maximum_absolute(orthogonality), vector_denominator ** 2)
            certificate = record["certificate"]
            require(residual_maximum <= Fraction.from_float(certificate["residual_max"])
                    + Fraction.from_float(certificate["residual_entry_roundoff"]), "Control residual bound fails")
            require(orthogonality_maximum <= Fraction.from_float(certificate["orthogonality_max"])
                    + Fraction.from_float(certificate["orthogonality_entry_roundoff"]), "Control orthogonality bound fails")
            checked.append({"reference": kind, "index": record["index"], "input_sha256": digest,
                            "exact_residual_entry_maximum": str(residual_maximum),
                            "exact_orthogonality_entry_maximum": str(orthogonality_maximum)})
            if record["index"] == 0:
                first_vectors, first_denominator = vector_integers, vector_denominator
            if record["index"] == 1:
                shift = int(round(float(np.trace(matrix)) / 128))
                centered, centered_denominator = integer_matrix(matrix - shift * np.eye(128))
                couplings = first_vectors.transpose() * centered * first_vectors
                coupling_denominator = first_denominator ** 2 * centered_denominator
                proof = result["symmetry_controls"][kind]
                bound = Fraction.from_float(proof["coupling_entry_error_bound"])
                edges = proof["certified_spanning_tree"]
                require(len(edges) == 127, "Incomplete symmetry spanning tree")
                reached = {0}
                margins = []
                for left, right, _ in edges:
                    require(left in reached and right not in reached, "Invalid spanning-tree edge")
                    reached.add(right)
                    coupling = Fraction(abs(int(couplings[left, right])), coupling_denominator)
                    require(coupling > bound, "An exact symmetry edge is unresolved")
                    margins.append(coupling - bound)
                require(reached == set(range(128)), "The common commutant is not resolved")
                symmetry[kind] = {"integer_edges_checked": 127, "connected_vertices": 128,
                                  "minimum_exact_margin": str(min(margins))}
    source = plan["protected_physical_benchmark"]["source_metric"]
    product = plan["protected_physical_benchmark"]["product_metric"]
    leading = source[0][0] * source[1][1] - source[0][1] * source[1][0]
    linear = -(product[0][0] * source[1][1] + source[0][0] * product[1][1]
               - product[0][1] * source[1][0] - source[0][1] * product[1][0])
    constant = product[0][0] * product[1][1] - product[0][1] * product[1][0]
    require(source[0][0] > 0 and leading > 0 and linear == -152 * leading
            and constant == 4480 * leading, "The complete physical determinant fails")
    return {"all_eight_fixed_controls_checked": True, "integer_entries_checked": 262144,
            "controls": checked, "symmetry_couplings": symmetry,
            "physical_characteristic_polynomial": [leading, linear, constant],
            "physical_exact_eigenvalues": [40, 112]}


def integer_rows(array):
    # Separate standard-library conversion for the fallback replay.
    ratio_rows = [[float(value).as_integer_ratio() for value in row] for row in array]
    exponent = max(denominator.bit_length() - 1 for row in ratio_rows for _, denominator in row)
    scale = 1 << exponent
    return [[numerator * (scale // denominator) for numerator, denominator in row]
             for row in ratio_rows], scale


def check_fallback_record(record, seed, generate):
    matrix, digest, _ = generate(record["reference"], seed, 128)
    require(digest == record["input_sha256"], "Fallback input changed")
    values, vectors = np.linalg.eigh(matrix)
    saved = base64.b64decode(record["eigenvalues_binary64_le"], validate=True)
    require(struct.pack("<128d", *values) == saved, "Fallback eigensystem changed")
    coefficients, coefficient_scale = integer_rows(matrix)
    vector_rows, vector_scale = integer_rows(vectors)
    eigenvalue_ratios = [float(value).as_integer_ratio() for value in values]
    eigenvalue_scale = max(denominator for _, denominator in eigenvalue_ratios)
    eigenvalue_integers = [numerator * (eigenvalue_scale // denominator)
                           for numerator, denominator in eigenvalue_ratios]
    common = max(coefficient_scale, eigenvalue_scale)
    columns = list(zip(*vector_rows))
    residual_squares, defect_squares = 0, 0
    for row in range(128):
        for column in range(128):
            residual = (sum(left * right for left, right in zip(coefficients[row], columns[column]))
                        * (common // coefficient_scale)
                        - vector_rows[row][column] * eigenvalue_integers[column] * (common // eigenvalue_scale))
            defect = sum(left * right for left, right in zip(columns[row], columns[column]))
            if row == column:
                defect -= vector_scale ** 2
            residual_squares += residual ** 2
            defect_squares += defect ** 2
    residual_squared = Fraction(residual_squares, (common * vector_scale) ** 2)
    defect_squared = Fraction(defect_squares, vector_scale ** 4)
    certificate = record["certificate"]
    proof = certificate["exact_frobenius"]
    require(Fraction(proof["residual_squared"]) == residual_squared
            and Fraction(proof["orthogonality_squared"]) == defect_squared,
            "The independent complete integer dot products differ")
    require(proof["square_root_enclosure_denominator_power"] == 120, "Square-root precision changed")
    bounds = []
    for name, squared in (("residual", residual_squared), ("orthogonality", defect_squared)):
        integer = int(proof[name + "_sqrt_upper_numerator"])
        upper = Fraction(integer, 1 << 120)
        require(upper * upper >= squared and (integer == 0 or Fraction(integer - 1, 1 << 120) ** 2 < squared),
                "An exact square-root enclosure is incorrect")
        bounds.append(upper)
    row_norm = Fraction.from_float(certificate["centred_matrix_row_norm_bound"])
    shift = certificate["centering_shift"]
    actual_row_norm = max(sum(abs(Fraction(coefficients[row][column], coefficient_scale)
                                  - (shift if row == column else 0)) for column in range(128))
                          for row in range(128))
    largest_value = max(abs(Fraction(numerator, denominator) - shift) for numerator, denominator in eigenvalue_ratios)
    require(row_norm >= actual_row_norm and bounds[1] < 1, "The exact polar bound prerequisites fail")
    require(Fraction.from_float(certificate["eigenvalue_error_bound"])
            >= bounds[0] + (row_norm + largest_value) * bounds[1], "The complete spectral bound is too small")
    return {"reference": record["reference"], "index": record["index"],
            "all_integer_entries_checked": 32768,
            "residual_squared": str(residual_squared), "orthogonality_squared": str(defect_squared)}


def audit(output, result, plan, seeds, generate):
    answer = check_controls(result, plan, seeds, generate)
    fallbacks = []
    for chunk in result["record_chunks"]:
        path = Path(output) / chunk["path"]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == chunk["sha256"], "A fallback source chunk changed")
        with gzip.open(path, "rt", encoding="ascii") as records:
            for line in records:
                record = json.loads(line)
                if "exact_frobenius" in record["certificate"]:
                    fallbacks.append(check_fallback_record(record, seeds[record["reference"]][record["index"]], generate))
    require([[row["reference"], row["index"]] for row in fallbacks] == result["exact_residual_fallbacks"],
            "A numerical fallback was not independently checked")
    answer.update({"schema": "independent-complete-numerical-controls-v2", "fallbacks": fallbacks,
                   "fallback_integer_entries_checked": len(fallbacks) * 32768,
                   "accepted": True,
                   "scope": "Every fixed control entry and symmetry edge; every fallback residual and orthogonality entry by separate Python integer dot products. Generator and eigensolver are shared declared components."})
    return answer
