"""Compare the full producer packet to a separately executed native dual audit."""
import argparse
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path
import time

from flint import fmpq_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def run(packet, independent, out):
    started = time.process_time_ns()
    raw, replay_raw = packet.read_bytes(), independent.read_bytes()
    data, replay = json.loads(gzip.decompress(raw)), json.loads(replay_raw)
    check(replay['passed'] is True, 'Independent execution did not pass')
    check(sha256((HERE / 'independent_grade_two_duals.py').read_bytes()).hexdigest() == replay['source_sha256'],
          'Independent executed source changed')
    check(data['source_snapshot_before'] == data['source_snapshot_after'], 'Producer source snapshots differ')
    for path, digest in data['source_snapshot_before'].items():
        check(sha256((ROOT / path).read_bytes()).hexdigest() == digest, 'Producer source hash differs')
    check(data['status'] == 'complete_exact_invariant_dual_frame', 'Producer packet is incomplete')
    check(data['native_weight_dotted_first'] == replay['weight_dotted_first'], 'Native weights differ')
    check(data['full_basis'] == replay['complete_basis'], 'Entire native ordered bases differ')
    check(data['full_ordered_dimension'] == replay['dimension'] == 257, 'Complete dimension differs')
    groups = {(row['source'], row['target']): row for row in replay['complete_generator_equations']}
    check(len(groups) == len(data['complete_generator_equations']) == 6, 'A simple generator is missing')
    rows, cursor = [], 0
    for row in data['complete_generator_equations']:
        comparison = groups[(row['source_slot'], row['target_slot'])]
        check(row['incoming_weight'] == comparison['incoming_weight'], 'An incoming weight differs')
        check(row['complete_incoming_dimension'] == comparison['incoming_dimension'], 'An entering dimension differs')
        check(row['complete_incoming_basis'] == comparison['complete_incoming_basis'], 'An entire incoming basis differs')
        check(row['images'] == comparison['full_columns'], 'A full literal generator column differs')
        check(row['equation_row_start'] == cursor, 'Equation intervals are not contiguous')
        for sparse in row['images']:
            coefficients = dict(sparse)
            rows.append([coefficients.get(index, 0) for index in range(257)])
        cursor += len(row['images'])
        check(row['equation_row_stop'] == cursor, 'Equation interval endpoint differs')
    check(cursor == data['complete_equation_count'] == replay['equation_count'] == 940, 'Complete equation count differs')
    check(data['exact_rank'] == replay['rational_rank'] == 247, 'Complete rational ranks differ')
    check(data['free_coordinates'] == replay['free_coordinates'], 'Full free-coordinate sets differ')
    check(data['kernel'] == replay['complete_dual_kernel'], 'Complete rational dual frames differ')
    check(data['dual_dimension'] == replay['invariant_dual_dimension'] == replay['weyl_character_dimension'] == 10,
          'Rational dual dimension and independent character differ')
    minor = data['rank_minor']
    check(len(set(minor['row_indices'])) == len(set(minor['column_indices'])) == 247, 'Rank minor repeats an index')
    determinant = fmpq_mat([[rows[row][column] for column in minor['column_indices']]
        for row in minor['row_indices']]).det()
    check(determinant and str(determinant) == minor['determinant'], 'Exact rank minor determinant differs')
    residuals = 0
    for vector in data['kernel']:
        values = {index: Fraction(value) for index, value in vector}
        for row in rows:
            check(sum(value * values.get(index, 0) for index, value in enumerate(row)) == 0,
                  'A full incoming generator equation has a nonzero dual residual')
            residuals += 1
    receipt = dict(schema='independent-complete-grade-two-dual-packet-review-v1', passed=True,
        packet_sha256=sha256(raw).hexdigest(), independent_execution_sha256=sha256(replay_raw).hexdigest(),
        reviewer_sha256=sha256(Path(__file__).read_bytes()).hexdigest(), complete_coordinates=257,
        complete_literal_generator_equations=940, exact_rank=247, exact_rank_minor_determinant=str(determinant),
        entire_invariant_dual_dimension=10, exact_residuals_checked=residuals,
        all_full_bases_and_native_columns_equal=True, all_rational_dual_vectors_equal=True,
        independent_weyl_character_equal=True, native_Q0_Q1_checked=False, higher_page_decision=False,
        shared_inputs='Native ordered trace conventions and python-flint; no producer implementation imported by independent enumeration or comparison',
        processor_ns=time.process_time_ns()-started)
    if out.exists():
        raise FileExistsError('Do not replace an immutable comparison receipt')
    out.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--packet', type=Path, required=True)
    parser.add_argument('--independent', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    arguments = parser.parse_args()
    run(arguments.packet.resolve(), arguments.independent.resolve(), arguments.out.resolve())
