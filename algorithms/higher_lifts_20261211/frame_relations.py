"""Every native relation on an exact injective full-flavour coordinate frame.

The accompanying frame contains exact rational kernels of all native scalar
raising equations, their modular rank certificates and every ordered word.
The determinant contraction makes each row flavour invariant. Consequently
equality on the entire certified frame is equality on all ordered words.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import gzip
import json
from pathlib import Path
import resource
import time

from flint import fmpq_mat

from commuting_transfer import CommutingTransfer
from relations import HERE, specifications


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    pivots = [next(j for j in range(reduced.ncols()) if reduced[i, j])
              for i in range(rank)]
    return rank, pivots


def run(frame_path, out):
    wall, cpu = time.monotonic(), time.process_time()
    frame = json.loads(gzip.decompress(frame_path.read_bytes()))
    assert frame['status'] == 'complete_exact_flavour_frame'
    basis = [tuple(map(tuple, word)) for word in frame['full_basis']]
    coordinates = frame['frame_coordinates']
    weight = frame['native_weight_dotted_first']
    assert weight == [6, 6, 4, 4, 4]
    source_hashes = {name: sha256((HERE / name).read_bytes()).hexdigest()
                     for name in ('frame_relations.py', 'relations.py',
                                  'commuting_transfer.py')}
    record = {'status': 'running', 'frame_file': frame_path.name,
              'frame_sha256': sha256(frame_path.read_bytes()).hexdigest(),
              'full_ordered_dimension': len(basis),
              'flavour_frame_dimension': len(coordinates),
              'coordinates': coordinates, 'native_weight_dotted_first': weight,
              'rows': [], 'source_sha256': source_hashes,
              'all_balanced_dotted_components_retained': True,
              'source_first_image_decision': False,
              'higher_differential_decision': False}

    def save():
        record.update(cpu_seconds=time.process_time() - cpu,
                      wall_seconds=time.monotonic() - wall,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        temporary = out.with_suffix('.partial')
        temporary.write_bytes(gzip.compress(
            json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
        temporary.replace(out)

    for index, spec in enumerate(specifications()):
        relation = CommutingTransfer(10, 4, spec)
        coefficients = [str(relation.commuting_coefficient(basis[column]))
                        for column in coordinates]
        record['rows'].append({'index': index, 'specification': spec,
                               'Pfaffian_degree': relation.pf_degree,
                               'coefficients': coefficients})
        relation.clear()
        save()
        print(json.dumps({'completed_rows': index + 1,
                          'cpu_seconds': record['cpu_seconds']}), flush=True)

    matrix = fmpq_mat([row['coefficients'] for row in record['rows']])
    rank, independent_rows = pivot_columns(matrix.transpose())
    independent = fmpq_mat([record['rows'][index]['coefficients']
                            for index in independent_rows])
    assert independent.rank() == rank
    _, selected_columns = pivot_columns(independent)
    minor = fmpq_mat([[independent[i, j] for j in selected_columns]
                     for i in range(rank)])
    inverse = minor.inv()
    weights = fmpq_mat([[matrix[i, j] for j in selected_columns]
                        for i in range(matrix.nrows())]) * inverse
    assert weights * independent == matrix
    homogeneous = []
    for index in range(matrix.nrows()):
        if index in independent_rows:
            continue
        row = {index: Fraction(1)}
        for column, independent_index in enumerate(independent_rows):
            value = Fraction(str(weights[index, column]))
            if value:
                row[independent_index] = -value
        homogeneous.append([[i, str(value)] for i, value in sorted(row.items())])
    assert len(homogeneous) == matrix.nrows() - rank
    record.update(status='complete_exact_ordered_relation_image',
                  rank=rank, independent_rows=independent_rows,
                  minor_frame_columns=selected_columns,
                  minor_full_columns=[coordinates[j] for j in selected_columns],
                  minor=[[str(minor[i, j]) for j in range(rank)]
                         for i in range(rank)],
                  minor_determinant=str(minor.det()),
                  every_row_weights=[[str(weights[i, j]) for j in range(rank)]
                                     for i in range(matrix.nrows())],
                  homogeneous_dimension=len(homogeneous),
                  full_homogeneous_basis=homogeneous,
                  exact_frame_residual_nonzeros=0,
                  reconstruction='For every block, sum the stored exact kernel columns with the corresponding frame coefficients. This gives every one of the 59169 ordered coefficients.')
    save()
    print(json.dumps({'status': record['status'], 'rank': rank,
                      'independent_rows': independent_rows,
                      'homogeneous_dimension': len(homogeneous),
                      'minor_determinant': record['minor_determinant'],
                      'cpu_seconds': record['cpu_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.frame, args.out)
