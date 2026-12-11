"""Complete invariant dual of the native grade-two ordered quotient.

All 257 ordered coordinates and all six incoming simple-generator maps
are retained. The exact kernel consists of covectors annihilating those
images; no cochain is averaged or transformed by an idempotent.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import argparse
import gzip
import json
import resource
import tarfile
import time

from flint import fmpq_mat

from invariant_frame import canonical
from ordered_basis import complete_ordered_basis

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent


def generator(word, source, target):
    result = Counter()
    for slot, trace in enumerate(word):
        if not trace[source] or (target < 2 and trace[target]):
            continue
        changed = list(trace)
        changed[source] -= 1
        changed[target] += 1
        sign, value = canonical(word[:slot] + (tuple(changed),) + word[slot + 1:])
        if sign:
            result[value] += sign * trace[source]
    return {word: value for word, value in result.items() if value}


def pivots(reduced, rank):
    return [next(column for column in range(reduced.ncols()) if reduced[row, column])
            for row in range(rank)]


def run(out):
    assert __debug__
    assert not out.exists()
    cpu, wall = time.process_time(), time.monotonic()
    source_paths = [Path(__file__).resolve(), HERE / 'invariant_frame.py', HERE / 'ordered_basis.py']
    before = {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest() for path in source_paths}
    weight = (8, 8, 2, 2, 2)
    basis, dimension = complete_ordered_basis(weight)
    assert dimension == len(basis) == 257
    positions = {word: index for index, word in enumerate(basis)}
    archive_path = ROOT / 'algorithms/structural_reduction_20261204/certificates/p10-complete.tar.gz'
    archive_bytes = archive_path.read_bytes()
    archive_hash = sha256(archive_bytes).hexdigest()
    with tarfile.open(fileobj=BytesIO(archive_bytes), mode='r:gz') as archive:
        member_bytes = archive.extractfile('p10/relations.json').read()
    archived = json.loads(member_bytes)
    old_basis = [tuple(map(tuple, word)) for word in archived['complete_stable_quotient_basis']]
    assert archived['complete_stable_quotient_dimension'] == len(old_basis) == 257
    assert len(set(old_basis)) == 257 and set(old_basis) == set(basis)
    archive_positions = {word: index for index, word in enumerate(old_basis)}
    rows, equations = [], []
    for source, target in ((1, 0), (0, 1), (3, 2), (2, 3), (4, 3), (3, 4)):
        shifted = list(weight)
        shifted[source] += 1
        shifted[target] -= 1
        domain, domain_dimension = complete_ordered_basis(shifted)
        images = []
        first_row = len(rows)
        for word in domain:
            image = generator(word, source, target)
            assert all(following in positions for following in image)
            values = {positions[following]: coefficient for following, coefficient in image.items()}
            images.append([[index, value] for index, value in sorted(values.items())])
            rows.append([values.get(index, 0) for index in range(dimension)])
        equations.append({'source_slot': source, 'target_slot': target,
                          'incoming_weight': shifted, 'complete_incoming_basis': domain,
                          'complete_incoming_dimension': domain_dimension,
                          'equation_row_start': first_row, 'equation_row_stop': len(rows),
                          'images': images})
    matrix = fmpq_mat(rows)
    reduced, rank = matrix.rref()
    pivot_columns = pivots(reduced, rank)
    free = [index for index in range(dimension) if index not in pivot_columns]
    kernel = []
    for coordinate in free:
        values = {coordinate: Fraction(1)}
        for row, pivot in enumerate(pivot_columns):
            if reduced[row, coordinate]:
                values[pivot] = Fraction(str(-reduced[row, coordinate]))
        assert all(sum(value * values.get(index, 0) for index, value in enumerate(row)) == 0
                   for row in rows)
        kernel.append([[index, str(value)] for index, value in sorted(values.items())])
    assert all(dict(values).get(coordinate, '0') == str(int(i == j))
               for i, values in enumerate(kernel) for j, coordinate in enumerate(free))
    transpose_reduced, transpose_rank = matrix.transpose().rref()
    assert transpose_rank == rank
    minor_rows = pivots(transpose_reduced, rank)
    minor = fmpq_mat([[matrix[row, col] for col in pivot_columns] for row in minor_rows])
    determinant = minor.det()
    assert determinant
    after = {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest() for path in source_paths}
    assert before == after and sha256(archive_path.read_bytes()).hexdigest() == archive_hash
    record = {'schema': 'complete-native-so19-grade-two-invariant-dual-v1',
              'status': 'complete_exact_invariant_dual_frame',
              'native_weight_dotted_first': weight, 'full_ordered_dimension': dimension,
              'full_basis': basis, 'complete_generator_equations': equations,
              'complete_equation_count': len(rows), 'exact_rank': rank,
              'dual_dimension': len(free), 'free_coordinates': free, 'kernel': kernel,
              'exact_residual_nonzeros': 0,
              'rank_minor': {'row_indices': minor_rows, 'column_indices': pivot_columns,
                             'determinant': str(determinant)},
              'archive_basis_comparison': {'archive_path': str(archive_path.relative_to(ROOT)),
                                          'archive_sha256': archive_hash,
                                          'member': 'p10/relations.json',
                                          'member_sha256': sha256(member_bytes).hexdigest(),
                                          'key': 'complete_stable_quotient_basis',
                                          'archive_indices_in_new_order': [archive_positions[word] for word in basis],
                                          'basis_only': True},
              'source_snapshot_before': before, 'source_snapshot_after': after,
              'higher_differential_decision': False, 'native_adjoint_identity_checked': False,
              'processor_seconds': time.process_time() - cpu,
              'wall_seconds': time.monotonic() - wall,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'scope': 'Complete contragredient scalar and dotted invariance equations on the entire grade-two ordered quotient. Every subsequent native adjoint and finite-relation descent identity remains a separate obligation.'}
    out.write_bytes(gzip.compress(json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
    print(json.dumps({key: record[key] for key in ('status', 'full_ordered_dimension',
                    'complete_equation_count', 'exact_rank', 'dual_dimension',
                    'processor_seconds', 'peak_rss_kib')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args().out)
