"""Independent complete first-image arithmetic and structural coverage review.

Run only after the producer reports complete_native_first_image. This
reconstructs all inverse-parent combinatorics, sums every saved rational
contraction, reconstructs all ordered coefficients and decides membership
in the accepted relation image. It does not reevaluate native Q1 or source
coefficients; that separate scientific obligation is stated explicitly.
"""
import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import time

from first_image_inventory import (compact_digest, reconstruct_inventory,
                                   require, word_from_json)
from first_image_provenance import (authenticate as authenticate_provenance,
                                    check_prefix_arithmetic,
                                    reauthenticate as reauthenticate_provenance)


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DATA = ROOT / 'algorithms/higher_lifts_20261211'
JOINT_HASH = '17b9a7cd028e900f1f474e0912063f441cb14ded8549479dcdfca94cebe2c620'
JOINT_REVIEW_HASH = 'f5914e09c7a4f47458c5cb06c78a28489cb9d57bd5279201dbbb902408d901e4'
JOINT_CHECKER_HASH = '84ad8c96220ecc7f809acad562cf71a4d3fc34d066a5287023535cad7e7411cc'
RELATION_REVIEW_HASH = 'f838c909299567773aa0de1ab7adc0e789a919984b479d485dba77cd8b3d22c3'
RELATION_CHECKER_HASH = 'f2e91d98ddc01864fb6bef1cebbd54ab31a9ce497eb7932fa31f7de9c0b47a53'
COVARIANCE_HASH = '4e5eca6f23793ae4b76c8bcbfad406d7c83a7f516a7de14acee4dcd4c032d27a'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    raw = path.read_bytes()
    return json.loads(gzip.decompress(raw) if path.suffix == '.gz' else raw)


def rational(value):
    require(isinstance(value, str), 'An exact rational coefficient is not a string')
    return Fraction(value)


def reconstruct(frame, coefficients):
    answer = [Fraction(0) for _ in frame['full_basis']]
    visited = []
    for block in frame['blocks']:
        require(len(block['free_coordinates']) == len(block['kernel']),
                'A complete frame block lost a kernel column')
        for coordinate, column in zip(block['free_coordinates'], block['kernel']):
            visited.append(coordinate)
            value = coefficients[coordinate]
            for index, coefficient in column:
                answer[index] += value * Fraction(coefficient)
    require(visited == frame['frame_coordinates'], 'The full frame coordinate order differs')
    require(all(answer[index] == coefficients[index] for index in visited),
            'The complete reconstructed vector fails its coordinate identity')
    return answer


def solve(matrix, right):
    work = [[Fraction(value) for value in row] + [Fraction(value)]
            for row, value in zip(matrix, right)]
    size = len(work)
    require(all(len(row) == size + 1 for row in work), 'The membership minor is not square')
    for column in range(size):
        pivot = next((i for i in range(column, size) if work[i][column]), None)
        require(pivot is not None, 'The authenticated relation minor is singular')
        work[column], work[pivot] = work[pivot], work[column]
        divisor = work[column][column]
        work[column] = [value / divisor for value in work[column]]
        for row in range(size):
            if row != column:
                coefficient = work[row][column]
                work[row] = [a - coefficient * b for a, b in zip(work[row], work[column])]
    return [row[-1] for row in work]


def residual(first, second):
    require(len(first) == len(second), 'A complete comparison has unequal dimensions')
    return [[index, str(a - b)] for index, (a, b) in enumerate(zip(first, second)) if a != b]


def verify(image_path, joint_path, flavour_path, relations_path):
    began, cpu = time.monotonic_ns(), time.process_time_ns()
    reviewer_snapshot = {name: digest(HERE / name) for name in (
        'verify_first_image.py', 'first_image_inventory.py', 'first_image_provenance.py')}
    image_bytes = image_path.read_bytes()
    image = json.loads(gzip.decompress(image_bytes) if image_path.suffix == '.gz' else image_bytes)
    require(image['status'] == 'complete_native_first_image',
            'Wait for complete_native_first_image before running this verifier')
    image_hash = sha256(image_bytes).hexdigest()
    del image_bytes
    joint, flavour, relations = map(read, (joint_path, flavour_path, relations_path))
    joint_review_path = HERE / 'joint-frame-review.json'
    relation_review_path = HERE / 'relation-image-review.json'
    joint_review, relation_review = map(read, (joint_review_path, relation_review_path))
    require(digest(joint_path) == JOINT_HASH
            and digest(joint_review_path) == JOINT_REVIEW_HASH
            and digest(HERE / 'verify_joint_frame.py') == JOINT_CHECKER_HASH,
            'The accepted complete joint frame or its independent review changed')
    require(joint_review['passed'] is True and joint_review['joint_packet_sha256'] == JOINT_HASH
            and joint_review['reviewer_sha256'] == JOINT_CHECKER_HASH
            and joint_review['complete_ordered_coordinates'] == 59169
            and joint_review['joint_kernel_dimension'] == 152
            and joint_review['all_three_raising_residuals_zero'] is True
            and joint_review['complete_152_coordinate_identity'] is True,
            'The full joint-kernel theorem is not authenticated')
    require(digest(relation_review_path) == RELATION_REVIEW_HASH
            and digest(HERE / 'verify_relation_image.py') == RELATION_CHECKER_HASH
            and relation_review['passed'] is True
            and relation_review['reviewer_sha256'] == RELATION_CHECKER_HASH
            and relation_review['packet_sha256'] == digest(relations_path)
            and relation_review['frame_sha256'] == digest(flavour_path),
            'The complete relation table or its accepted rational review changed')
    require(relation_review['exact_rational_rank'] == 3
            and relation_review['homogeneous_dimension'] == 53
            and relation_review['exact_row_span_residuals_checked'] == 56 * 211
            and relation_review['exact_homogeneous_residuals_checked'] == 53 * 211
            and relation_review['full_homogeneous_free_coordinate_identity'] is True,
            'The full relation span or homogeneous freedom is not authenticated')
    require(digest(HERE / 'SOURCE_COVARIANCE.md') == COVARIANCE_HASH,
            'The accepted full-source covariance argument changed')
    require(joint['status'] == 'complete_exact_flavour_and_dotted_frame'
            and flavour['status'] == 'complete_exact_flavour_frame'
            and joint['full_basis'] == flavour['full_basis']
            and joint['native_weight_dotted_first'] == flavour['native_weight_dotted_first'] == [6, 6, 4, 4, 4],
            'The source and relation frames do not share the same full ordered universe')
    basis = tuple(tuple(map(tuple, word)) for word in joint['full_basis'])
    coordinates = joint['frame_coordinates']
    require(len(basis) == len(set(basis)) == 59169
            and len(coordinates) == len(set(coordinates)) == 152
            and len(flavour['frame_coordinates']) == 211,
            'An authenticated complete dimension is missing')
    require(image['source_parameters'] == {'N': 19, 'p': 10, 'r': 5}
            and image['frame_sha256'] == JOINT_HASH
            and image['independent_joint_frame_review_sha256'] == JOINT_REVIEW_HASH
            and image['full_ordered_dimension'] == 59169
            and image['coordinates'] == coordinates
            and image['complete_first_image_constructed'] is True
            and len(image['values']) == 152 and len(image['full_first_image']) == 59169,
            'The complete source first-image packet has an invalid scope')
    before, after = image['source_snapshot_before'], image['source_snapshot_after']
    require(before == after, 'A production source changed during the complete calculation')
    required_sources = {
        'algorithms/higher_lifts_20261211/first_image_frame.py',
        'algorithms/higher_lifts_20261211/relations.py',
        'algorithms/structural_reduction_20261204/cyclic_relations.py',
        'algorithms/structural_reduction_20261204/dressed_relations.py',
        'algorithms/structural_reduction_20261204/linear.py',
        'algorithms/native_solver_20261204/so11_algebra.py',
    }
    require(required_sources <= set(before), 'The source snapshot omits a required producer definition')
    for name, expected in after.items():
        require(digest(ROOT / name) == expected, 'A recorded source changed after execution: ' + name)
    require(image['source_permutation_characters'] == {
        'scalar_determinant_degree': 5, 'dotted_determinant_degree': 5},
        'The orbit reuse has the wrong source determinant characters')
    provenance, saved_prefixes, provenance_files = authenticate_provenance(ROOT, image)

    def progress(stage, **values):
        pause = Path('/tmp/quantum-lifts-higher.pause')
        if pause.exists():
            print(json.dumps({'status': 'paused_for_isolated_trial'}), flush=True)
            while pause.exists():
                time.sleep(0.5)
            print(json.dumps({'status': 'resumed_first_image_review'}), flush=True)
        print(json.dumps(dict(stage=stage, **values,
                              processor_nanoseconds=time.process_time_ns() - cpu)), flush=True)

    groups, coverage = reconstruct_inventory(basis, coordinates, progress)
    for key in ('ordered_representative_count', 'complete_inverse_parent_count',
                'complete_inverse_parent_sha256', 'odd_active_trace_zero_parents',
                'negative_stabilizer_parents', 'quantum_action_orbit_count',
                'complete_parent_transform_sha256'):
        require(coverage[key] == image[key], 'The independent complete inventory differs: ' + key)
    require(image['completed_quantum_action_orbits'] == coverage['quantum_action_orbit_count'],
            'The native quantum-action orbit pass was not completed')
    provenance['independent_saved_prefix_arithmetic'] = check_prefix_arithmetic(
        image, groups, saved_prefixes)
    del saved_prefixes
    values = {index: Fraction(0) for index in coordinates}
    last_parent, nonzero_sources = None, 0
    weight_entries = 0
    retained = set()
    for row in image['contraction_rows']:
        parent = word_from_json(row['parent'])
        require(parent in groups and parent not in retained,
                'A contraction row is duplicated or absent from the complete orbit inventory')
        require(last_parent is None or last_parent < parent,
                'Contraction rows are not in their complete native orbit order')
        last_parent = parent
        retained.add(parent)
        coefficient = rational(row['source_coefficient'])
        nonzero_sources += bool(coefficient)
        entries = row['weights']
        require(entries and entries == sorted(entries)
                and len({index for index, _ in entries}) == len(entries),
                'A saved full contraction has missing, repeated or reordered coordinates')
        for index, encoded in entries:
            require(index in values, 'A contraction coefficient is outside the entire joint frame')
            weight = rational(encoded)
            require(weight != 0, 'A retained contraction weight is zero')
            values[index] += coefficient * weight
            weight_entries += 1
    require(nonzero_sources == image['nonzero_source_orbits'],
            'The exact nonzero source-orbit count differs')
    require([values[index] for index in coordinates] == list(map(rational, image['values'])),
            'The independently summed full 152-coordinate vector differs')
    full = reconstruct(joint, values)
    require(full == list(map(rational, image['full_first_image'])),
            'The independently reconstructed 59169-coordinate first image differs')
    progress('complete first-image arithmetic', contraction_rows=len(retained),
             exact_weight_entries=weight_entries, full_coordinates=len(full))

    scalar_coordinates = flavour['frame_coordinates']
    require(relations['coordinates'] == scalar_coordinates and len(relations['rows']) == 56,
            'The complete relation frame changed')
    matrix = [list(map(rational, row['coefficients'])) for row in relations['rows']]
    require(all(len(row) == 211 for row in matrix), 'A full relation row is incomplete')
    independent = relation_review['independent_rows']
    columns = relation_review['minor_frame_columns']
    target = [full[index] for index in scalar_coordinates]
    transpose = [[matrix[index][column] for index in independent] for column in columns]
    coefficients = solve(transpose, [target[column] for column in columns])
    proposed = [sum(coefficients[k] * matrix[index][column]
                    for k, index in enumerate(independent)) for column in range(211)]
    scalar_residual = residual(target, proposed)
    full_proposed = reconstruct(flavour, dict(zip(scalar_coordinates, proposed)))
    full_residual = residual(full, full_proposed)
    require(bool(scalar_residual) == bool(full_residual),
            'Complete scalar-frame membership and full ordered membership disagree')

    row_54 = reconstruct(flavour, dict(zip(scalar_coordinates, matrix[54])))
    row_54_residual = residual(full, [-840 * value for value in row_54])
    candidate = [Fraction(1050), Fraction(-420), Fraction(-1260)]
    require(independent == [1, 9, 18], 'The coefficient hypothesis has different row labels')
    candidate_frame = [sum(candidate[k] * matrix[index][column]
                           for k, index in enumerate(independent)) for column in range(211)]
    candidate_full = reconstruct(flavour, dict(zip(scalar_coordinates, candidate_frame)))
    candidate_residual = residual(full, candidate_full)
    require(digest(image_path) == image_hash, 'The completed source packet changed during its review')
    for name, expected in after.items():
        require(digest(ROOT / name) == expected, 'A recorded producer source changed during review: ' + name)
    reauthenticate_provenance(ROOT, provenance_files)
    require(reviewer_snapshot == {name: digest(HERE / name) for name in reviewer_snapshot},
            'An independent reviewer source changed during execution')
    return dict(schema='independent-complete-first-image-arithmetic-coverage-v2',
        passed=True, reviewer='chaos_calibration',
        reviewer_sha256=digest(Path(__file__).resolve()),
        inventory_reviewer_sha256=digest(HERE / 'first_image_inventory.py'),
        provenance_reviewer_sha256=digest(HERE / 'first_image_provenance.py'),
        reviewer_snapshot=reviewer_snapshot,
        first_image_packet_sha256=image_hash,
        joint_frame_sha256=JOINT_HASH, joint_frame_review_sha256=JOINT_REVIEW_HASH,
        relation_packet_sha256=digest(relations_path), relation_review_sha256=RELATION_REVIEW_HASH,
        covariance_proof_sha256=COVARIANCE_HASH, source_snapshot=after,
        continuation_provenance=provenance,
        source_parameters={'N': 19, 'p': 10, 'r': 5},
        complete_joint_coordinates=152, complete_scalar_coordinates=211,
        complete_ordered_coordinates=59169, independently_rebuilt_coverage=coverage,
        contraction_rows=len(retained), exact_contraction_weight_entries=weight_entries,
        independently_counted_nonzero_source_orbits=nonzero_sources,
        omitted_zero_accumulated_action_orbits=coverage['quantum_action_orbit_count'] - len(retained),
        exact_152_coordinate_sum_verified=True, full_59169_coordinate_reconstruction_verified=True,
        full_reconstructed_source_sha256=compact_digest([str(value) for value in full]),
        nonzero_full_source_coordinates=sum(bool(value) for value in full),
        relation_membership=dict(passed=not full_residual, independent_rows=independent,
            solved_coefficients=[str(value) for value in coefficients],
            scalar_frame_residuals=scalar_residual, full_ordered_residuals=full_residual,
            full_homogeneous_recipe_dimension=53),
        tested_hypotheses=dict(
            minus_840_row_54=dict(passed=not row_54_residual,
                                 checked_ordered_coordinates=59169,
                                 residuals=row_54_residual),
            coefficients_1050_minus420_minus1260=dict(passed=not candidate_residual,
                independent_rows=independent, checked_ordered_coordinates=59169,
                residuals=candidate_residual)),
        production_modules_imported=False,
        native_Q1_coefficients_recomputed=False,
        native_source_coefficients_recomputed=False,
        numerical_zero_action_omissions_independently_recomputed=False,
        exact_structural_zero_exclusions_independently_rebuilt=True,
        scope='Complete rational contraction arithmetic, independent inverse-parent/orbit coverage, full ordered reconstruction and relation membership. Native Q1/source coefficients and zero accumulated-action omissions remain the authenticated producer calculation, not a separate full kernel replay. No higher differential is decided.',
        processor_nanoseconds=time.process_time_ns() - cpu,
        elapsed_nanoseconds=time.monotonic_ns() - began,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--image', type=Path, default=DATA / 'so19-complete-first-image-continuation-1.json.gz')
    parser.add_argument('--joint', type=Path, default=DATA / 'so19-joint-frame.json.gz')
    parser.add_argument('--flavour', type=Path, default=DATA / 'so19-flavour-frame-efficient.json.gz')
    parser.add_argument('--relations', type=Path, default=DATA / 'so19-complete-relation-image.json.gz')
    parser.add_argument('--out', type=Path, default=HERE / 'first-image-arithmetic-review.json')
    args = parser.parse_args()
    result = verify(args.image, args.joint, args.flavour, args.relations)
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
