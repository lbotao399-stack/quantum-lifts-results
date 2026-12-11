"""Independent rational review of the complete SO(19) ordered relation image.

This imports no producer module and uses only Python Fraction arithmetic.
The separately executed literal trace-log replay authenticates all native
entries; this checker authenticates that receipt and independently proves
the complete row rank and every homogeneous relation on the full frame.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import resource
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
DATA = ROOT / 'algorithms/higher_lifts_20261211'
FRAME_HASH = '52c0d60b59d5bd68261284775b1c581327ffc324e06f6d7ec509a70059c86e2d'
FRAME_REVIEWER_HASH = 'ece409feb62124f432878d35d27d0071913e6c93e4c74525bf1ec1e7bf92ddf5'


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def packet(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def complete_recipes():
    patterns = [('pm', 'pm'), ('pm', 'ss'), ('ps', 'ms'),
                ('pm', 'ps'), ('pm', 'ms'), ('pms',), ('pm',), ('closed',)]
    answer = []
    for pattern in patterns:
        plus_count = 4 - sum('p' in kind or kind == 'closed' for kind in pattern)
        minus_count = 4 - sum('m' in kind or kind == 'closed' for kind in pattern)
        scalar_slots = sum(kind.count('s') for kind in pattern if kind != 'closed')
        auxiliary_axes = scalar_slots + int('pms' in pattern)
        for axes in product(range(3), repeat=auxiliary_axes):
            for plus in combinations(range(3), plus_count):
                for minus in combinations(range(3), minus_count):
                    answer.append(dict(pattern=list(pattern), indices=list(axes),
                                       plus=list(plus), minus=list(minus)))
    require(len(answer) == 56, 'The complete eight-core recipe domain is incorrect')
    return answer


def row_basis(matrix):
    """Exact Gaussian elimination; return independent original row indices."""
    echelon = []
    independent = []
    for index, original in enumerate(matrix):
        row = original.copy()
        for pivot, previous in echelon:
            factor = row[pivot]
            if factor:
                row = [entry - factor * value for entry, value in zip(row, previous)]
        nonzero = next((j for j, value in enumerate(row) if value), None)
        if nonzero is not None:
            factor = row[nonzero]
            echelon.append((nonzero, [value / factor for value in row]))
            independent.append(index)
    return independent, [pivot for pivot, _ in echelon]


def determinant(matrix):
    work = [row.copy() for row in matrix]
    value = Fraction(1)
    for column in range(len(work)):
        pivot = next((j for j in range(column, len(work)) if work[j][column]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            work[column], work[pivot] = work[pivot], work[column]
            value = -value
        entry = work[column][column]
        value *= entry
        for row in range(column + 1, len(work)):
            coefficient = work[row][column] / entry
            for j in range(column + 1, len(work)):
                work[row][j] -= coefficient * work[column][j]
            work[row][column] = Fraction(0)
    return value


def solve(matrix, right):
    work = [row.copy() + [value] for row, value in zip(matrix, right)]
    for column in range(len(work)):
        pivot = next(j for j in range(column, len(work)) if work[j][column])
        work[column], work[pivot] = work[pivot], work[column]
        divisor = work[column][column]
        work[column] = [value / divisor for value in work[column]]
        for row in range(len(work)):
            if row != column:
                coefficient = work[row][column]
                work[row] = [a - coefficient * b for a, b in zip(work[row], work[column])]
    return [row[-1] for row in work]


def verify(frame_path, relation_path, replay_path):
    began, cpu = time.monotonic_ns(), time.process_time_ns()
    frame = packet(frame_path)
    relations = packet(relation_path)
    replay = packet(replay_path)
    review_path = HERE / 'flavour-frame-efficient-review.json'
    review = json.loads(review_path.read_bytes())
    require(digest(frame_path) == FRAME_HASH, 'The independently reviewed complete frame changed')
    require(review['passed'] is True and review['packet_sha256'] == FRAME_HASH,
            'The independent complete frame receipt is not valid')
    require(review['reviewer_sha256'] == FRAME_REVIEWER_HASH
            and digest(HERE / 'verify_flavour_frame.py') == FRAME_REVIEWER_HASH,
            'The authenticated independent frame checker changed')
    require(review['complete_ordered_coordinates'] == 59169
            and review['exact_flavour_singlet_dimension'] == 211
            and review['complete_free_coordinate_identity'] is True,
            'The complete injective flavour-frame theorem is not certified')
    require(frame['status'] == 'complete_exact_flavour_frame'
            and len(frame['full_basis']) == 59169
            and len(frame['frame_coordinates']) == 211,
            'The packet is not the complete ordered flavour frame')
    coordinates = frame['frame_coordinates']
    require(len(set(coordinates)) == 211 and all(0 <= j < 59169 for j in coordinates),
            'The complete frame has invalid coordinates')
    require(relations['status'] == 'complete_exact_ordered_relation_image'
            and relations['frame_sha256'] == FRAME_HASH
            and relations['coordinates'] == coordinates
            and relations['full_ordered_dimension'] == 59169
            and relations['flavour_frame_dimension'] == 211
            and relations['native_weight_dotted_first'] == [6, 6, 4, 4, 4]
            and relations['all_balanced_dotted_components_retained'] is True,
            'The relation image has an incorrect complete native domain')
    for name, expected in relations['source_sha256'].items():
        require(digest(DATA / name) == expected, 'A production source changed: ' + name)
    require(replay['status'] == 'passed_complete_literal_all_entry_replay'
            and replay['frame_sha256'] == FRAME_HASH
            and replay['optimized_packet_sha256'] == digest(relation_path)
            and replay['independent_frame_review_sha256'] == digest(review_path)
            and replay['full_ordered_dimension'] == 59169
            and replay['frame_dimension'] == 211
            and replay['exact_entries_compared'] == 56 * 211
            and replay['mismatches'] == [],
            'The complete literal trace-log replay did not pass')
    require(replay['source_snapshot_before'] == replay['source_snapshot_after'],
            'A literal replay source changed during execution')
    for name, expected in replay['source_snapshot_after'].items():
        require(digest(ROOT / name) == expected, 'A literal replay source changed: ' + name)
    require(len(relations['rows']) == len(replay['rows']) == 56,
            'The relation presentation is incomplete')
    matrix = []
    for index, specification in enumerate(complete_recipes()):
        row = relations['rows'][index]
        literal = replay['rows'][index]
        require(row['index'] == literal['index'] == index
                and row['specification'] == specification,
                'A native exceptional recipe is missing or reordered')
        degree = 24 - 2 - sum(2 if kind == 'closed' else len(kind) - 1
                              for kind in specification['pattern'])
        require(row['Pfaffian_degree'] == degree and degree > 19,
                'A purported finite relation has insufficient Pfaffian degree')
        require(len(row['coefficients']) == len(literal['coefficients']) == 211,
                'An entire native relation row was not retained')
        values = list(map(Fraction, row['coefficients']))
        require(values == list(map(Fraction, literal['coefficients'])),
                'An independently replayed native relation entry differs')
        matrix.append(values)

    independent, columns = row_basis(matrix)
    rank = len(independent)
    require(rank == relations['rank'] and independent == relations['independent_rows'],
            'The independent exact row rank or row basis differs')
    require(columns == relations['minor_frame_columns']
            and [coordinates[j] for j in columns] == relations['minor_full_columns'],
            'The independently selected full-frame minor differs')
    minor = [[matrix[i][j] for j in columns] for i in independent]
    minor_determinant = determinant(minor)
    require(minor_determinant != 0
            and minor_determinant == Fraction(relations['minor_determinant'])
            and minor == [list(map(Fraction, row)) for row in relations['minor']],
            'The independent rational minor is incorrect')
    transposed = [[minor[i][j] for i in range(rank)] for j in range(rank)]
    weights = [solve(transposed, [row[j] for j in columns]) for row in matrix]
    require(weights == [list(map(Fraction, row)) for row in relations['every_row_weights']],
            'The independent row-span coefficients differ')
    for row, coefficients in zip(matrix, weights):
        for column in range(211):
            require(row[column] == sum(coefficients[j] * matrix[index][column]
                                       for j, index in enumerate(independent)),
                    'An exact complete relation-row identity failed')

    free = [j for j in range(56) if j not in independent]
    homogeneous = relations['full_homogeneous_basis']
    require(len(homogeneous) == len(free) == relations['homogeneous_dimension'],
            'The homogeneous relation space is incomplete')
    for free_index, encoded in zip(free, homogeneous):
        vector = {index: Fraction(value) for index, value in encoded}
        require(len(vector) == len(encoded) and all(0 <= index < 56 for index in vector),
                'A homogeneous vector has duplicated or invalid entries')
        expected = {free_index: Fraction(1)}
        expected.update({index: -weights[free_index][j]
                         for j, index in enumerate(independent) if weights[free_index][j]})
        require(vector == expected, 'The independent full homogeneous basis differs')
        for column in range(211):
            require(sum(value * matrix[index][column] for index, value in vector.items()) == 0,
                    'A homogeneous relation fails on the complete native frame')
    return dict(schema='independent-complete-ordered-relation-image-v1', passed=True,
        reviewer='chaos_calibration', reviewer_sha256=digest(Path(__file__).resolve()),
        packet_sha256=digest(relation_path), literal_replay_sha256=digest(replay_path),
        frame_sha256=FRAME_HASH, frame_review_sha256=digest(review_path),
        native_weight_dotted_first=[6, 6, 4, 4, 4], full_ordered_coordinates=59169,
        complete_flavour_frame_dimension=211, complete_exceptional_recipes=56,
        all_balanced_dotted_components_retained=True, exact_native_entries_replayed=56 * 211,
        exact_rational_rank=rank, independent_rows=independent,
        minor_frame_columns=columns, minor_full_columns=[coordinates[j] for j in columns],
        minor=[[str(value) for value in row] for row in minor],
        minor_determinant=str(minor_determinant), homogeneous_dimension=len(free),
        exact_row_span_residuals_checked=56 * 211,
        exact_homogeneous_residuals_checked=len(free) * 211,
        row_54_identity=dict(independent_rows=independent,
                             coefficients=[str(value) for value in weights[54]],
                             exact_frame_residuals_checked=211,
                             residual_nonzeros=0),
        full_homogeneous_free_coordinate_identity=True,
        all_residuals_zero=True, producer_modules_imported=False,
        shared_inputs=['The native Pfaffian path recipes, determinant contraction, marker signs and spectator normalization are shared definitions of the literal and optimized evaluators.',
                       'Completeness beyond the certified injective frame uses the reviewed scalar covariance and whole ordered-relation presentation proofs.'],
        scope='Complete finite-relation image in the full stable ordered flavour-singlet quotient; no raw relation rank, source first-image decision, or higher differential decision.',
        processor_nanoseconds=time.process_time_ns() - cpu,
        elapsed_nanoseconds=time.monotonic_ns() - began,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, default=DATA / 'so19-flavour-frame-efficient.json.gz')
    parser.add_argument('--relations', type=Path, default=DATA / 'so19-complete-relation-image.json.gz')
    parser.add_argument('--literal', type=Path, default=DATA / 'so19-literal-relation-replay.json.gz')
    parser.add_argument('--out', type=Path, default=HERE / 'relation-image-review.json')
    args = parser.parse_args()
    receipt = verify(args.frame, args.relations, args.literal)
    args.out.write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))
