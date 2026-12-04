#!/usr/bin/env python3
"""Complete native length-two factor cohomology needed by the Sp4 product test.

There is no one-letter invariant for the simple symplectic Lie algebra.  Every
proper product of total length eleven therefore has factors of length at most
nine.  A length-nine factor has coordinate degree nine, ten or eleven.  At degree
nine it uses only first Taylor letters, so its Q0 vanishes universally.  The two
remaining cases leave a length-two factor of coordinate degree two or three.
This file exhausts that small complementary space, including its differential;
it supplies no higher-length fortuity conclusion.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import resource
import sys
import time

from flint import fmpz_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "algorithms/native_solver_20261204"))
import sp3_native as native
from sp3_verify import q_literal
sys.path.insert(0, str(ROOT / "algorithms/sp4_discovery_20261204"))
from super_transport import raw_q


def encoded_row(row):
    return [[int(value), native.encoded(word)] for word, value in sorted(row.items())]


def run(output):
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    sectors, complements = [], []
    first_letters = [(1, 0, ()), (0, 1, ()), (0, 0, (0,))]
    assert all(not raw_q((letter,)) for letter in first_letters)
    assert all(not native.differential(((letter,),)) for letter in first_letters)
    assert all(not q_literal({((letter,),): 1}) for letter in first_letters)
    for total_degree in (2, 3):
        for theta in range(3):
            dotted_degree = total_degree - theta
            if dotted_degree < 0:
                continue
            for minus in range(dotted_degree // 2 + 1):
                plus = dotted_degree - minus
                weight = (plus, minus, theta, 0, 0)
                groups, construction = native.highest_weights(weight, 2)
                character = native.dimensions(weight, 2, 4)
                assert character == {degree: len(rows) for degree, rows in groups.items()}
                rows = [row for values in groups.values() for row in values]
                images = [native.q(row) for row in rows]
                assert images == [q_literal(row) for row in rows]
                assert all(not q_literal(image) for image in images)
                words = sorted({word for image in images for word in image})
                matrix = fmpz_mat(len(words), len(rows))
                for i, word in enumerate(words):
                    for j, image in enumerate(images):
                        matrix[i, j] = image.get(word, 0)
                kernel, dimension = matrix.nullspace()
                exact_rank = int(matrix.rank())
                assert exact_rank + dimension == len(rows)
                cycles = []
                for j in range(dimension):
                    row = native.combine(rows, {i: int(kernel[i, j])
                                                for i in range(len(rows)) if kernel[i, j]})
                    assert not native.q(row) and not q_literal(row)
                    assert all(not native.combine([native.raising(word, operator)
                                                   for word in row],
                                                  {i: value for i, value in enumerate(row.values())})
                               for operator in (1, 2, 3))
                    cycles.append(encoded_row(row))
                if dimension:
                    complement = [3 - minus, 3 - plus, 7 - theta, 0, 0]
                    assert min(complement) >= 0
                    complements.append(dict(factor_weight=list(weight),
                                            factor_cohomology_dimension=dimension,
                                            length_nine_factor_weight=complement))
                sectors.append(dict(weight=list(weight), length=2,
                                    coordinate_degree=total_degree,
                                    full_formal_dimension=len(rows),
                                    finite_Sp4_dimension=sum(character.values()),
                                    exact_Q0_rank=exact_rank,
                                    incoming_length_one_invariant_dimension=0,
                                    complete_cohomology_dimension=dimension,
                                    source_rows=[encoded_row(row) for row in rows],
                                    Q0_images=[encoded_row(row) for row in images],
                                    kernel_coefficients=[[int(kernel[i, j]) for i in range(len(rows))]
                                                         for j in range(dimension)],
                                    cohomology_representatives=cycles,
                                    full_generation=construction))
    assert len(complements) == 7
    result = dict(passed=True,
                  scope="All one-flavour length-two native Sp4 cohomology of coordinate degrees two and three",
                  weight_order="dotted_plus,dotted_minus,theta1,theta2,theta3",
                  sectors=sectors,
                  complete_length_nine_complement_channels=complements,
                  excluded_eighth_complement=[3, 0, 7, 0, 0],
                  excluded_complement_reason="Its length-two factor at weight (3,0,0,0,0) has zero Q0 cohomology.",
                  complementary_degree_four_case="Its length-nine factor has coordinate degree nine. Every letter then has degree one and Q0 of each letter is identically zero before imposing trace identities, so every such factor lifts stably.",
                  all_allowed_first_letters_have_zero_Q0=True,
                  first_letter_free_tensor_splitter_sha256=native.sha256(ROOT / "algorithms/sp4_discovery_20261204/super_transport.py"),
                  higher_length_fortuity_product_descendant_or_score_claim=False,
                  literal_source_inputs=native.source_inputs(),
                  code_sha256=native.sha256(__file__),
                  wall_ns=time.monotonic_ns() - start,
                  cpu_ns=time.process_time_ns() - cpu,
                  max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    output.parent.mkdir(parents=True, exist_ok=True)
    native.save_json(output, result)
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ("literal_source_inputs", "sectors")}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)
