"""Third, targeted matrix-colour evaluation of the length-seven/eight minors.

No saved diagonal polynomial or earlier coefficient-engine routine enters
the coefficient calculation. Each chosen coefficient is extracted directly
from all three-colour assignments to the complete literal trace word.
"""
from collections import Counter
from functools import cache
from hashlib import sha256
import gzip
from itertools import permutations, product
import json
from pathlib import Path


PACKAGE = Path(__file__).resolve().parent
ROOT = PACKAGE.parents[1]


@cache
def coefficient(word, scalar, ghosts):
    scalar_jet, scalar_colour = scalar
    flattened = [(letter, trace_index) for trace_index, trace in enumerate(word) for letter in trace]
    even = [(letter, trace_index) for letter, trace_index in flattened if letter[2]]
    assert len(even) == 1
    if even[0][0][:2] != scalar_jet:
        return 0
    odd = [(letter[:2], trace_index) for letter, trace_index in flattened if not letter[2]]
    if Counter(jet for jet, unused in odd) != Counter(jet for jet, unused in ghosts):
        return 0
    assert len(set(ghosts)) == len(ghosts)
    matches = {jet: tuple(i for i, (other, unused) in enumerate(ghosts) if jet == other)
               for jet, unused in odd}
    total = 0
    for colours in product(range(3), repeat=len(word)):
        even_colour = colours[even[0][1]]
        if even_colour < 2 and even_colour != scalar_colour:
            continue
        scalar_factor = -1 if even_colour == 2 else 1

        def visit(position, occupied, factor):
            if position == len(odd):
                return factor
            jet, trace_index = odd[position]
            colour = colours[trace_index]
            subtotal = 0
            for index in matches[jet]:
                if occupied >> index & 1 or (colour < 2 and ghosts[index][1] != colour):
                    continue
                sign = -1 if (occupied >> (index+1)).bit_count() % 2 else 1
                subtotal += visit(position+1, occupied | (1 << index),
                                  factor*sign*(-1 if colour == 2 else 1))
            return subtotal

        total += visit(0, 0, scalar_factor)
    return total


def determinant_by_permutations(matrix):
    """Independent exact Leibniz determinant; only orders six and eight."""
    size, result = len(matrix), 0
    for order in permutations(range(size)):
        value = 1
        for i, j in enumerate(order):
            value *= matrix[i][j]
            if not value:
                break
        if value:
            inversions = sum(order[i] > order[j] for i in range(size) for j in range(i+1, size))
            result += -value if inversions % 2 else value
    return result


def check(raw, selected, minor):
    representatives = [{tuple(tuple(tuple(letter) for letter in trace) for trace in word): value
                        for word, value in raw["representatives"][column]} for column in selected]
    actual = []
    for label in minor["row_labels"]:
        scalar = (tuple(label["scalar_jet"]), label["scalar_diagonal"])
        ghosts = tuple((tuple(factor["jet"]), factor["diagonal"]) for factor in label["ordered_ghost_factors"])
        actual.append([sum(value*coefficient(word, scalar, ghosts) for word, value in poly.items())
                       for poly in representatives])
    assert actual == minor["matrix"]
    determinant = determinant_by_permutations(actual)
    assert determinant == minor["determinant"] != 0
    return dict(length=raw["length"], selected_columns_zero_based=selected,
                complete_trace_terms_checked=sum(map(len, representatives)),
                matrix_recomputed_from_literal_three_colour_traces=actual,
                exact_determinant_by_permutations=determinant,
                coefficient_method="Direct three-colour assignments and occupied exterior-coordinate matching; no prior diagonal routine.")


def calculate():
    # The bilinear trace on diag(x0,x1,-x0-x1) is [[2,1],[1,2]].
    control = (((0, 0, 1), (1, 0, 0)),)
    assert coefficient(control, ((0, 0), 0), (((1, 0), 0),)) == 2
    assert coefficient(control, ((0, 0), 0), (((1, 0), 1),)) == 1
    assert coefficient(control, ((0, 0), 1), (((1, 0), 1),)) == 2
    archive_manifest = json.loads((PACKAGE/"closed_seven_primitive_archive.json").read_bytes())
    archive = PACKAGE/archive_manifest["archive"]
    assert sha256(archive.read_bytes()).hexdigest() == archive_manifest["archive_sha256"]
    uncompressed = gzip.decompress(archive.read_bytes())
    assert sha256(uncompressed).hexdigest() == archive_manifest["decompressed_sha256"]
    seven = json.loads(uncompressed)
    eight_path = PACKAGE.parent/"su3_remaining_orbits_20261213/closed_eight.json"
    eight = json.loads(eight_path.read_bytes())
    registration_path = eight_path.with_name("closed_eight_registration.json")
    registration = json.loads(registration_path.read_bytes())
    assert eight["registration_sha256"] == sha256(registration_path.read_bytes()).hexdigest()
    for name, expected in registration["source_sha256"].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == expected
    cases = [check(seven, list(range(8)), seven["Cartan_minor"]),
             check(eight, eight["cartan_minor"]["selected_columns_zero_based"], eight["cartan_minor"])]
    return dict(schema="su3-constructive-minors-direct-colour-review-v1",
                implementation_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                seven_archive_sha256=archive_manifest["archive_sha256"],
                seven_decompressed_sha256=archive_manifest["decompressed_sha256"],
                eight_receipt_sha256=sha256(eight_path.read_bytes()).hexdigest(),
                elementary_colour_metric_controls=3, cases=cases, score_change=0)


if __name__ == "__main__":
    result = calculate()
    (PACKAGE/"review_constructive_minors.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result))
