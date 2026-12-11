"""Add all dotted raising equations to the complete exact flavour kernel.

This supplies an injective coordinate frame for an invariant native source
image. It is not used to discard any balanced components of finite relations.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import argparse
import gzip
import json
from pathlib import Path
import time

from flint import fmpq_mat

from choose_frame import orientation_bound
from invariant_frame import canonical, key


def dotted_raising(word):
    values = Counter()
    for slot, trace in enumerate(word):
        if not trace[1] or trace[0]:
            continue
        changed = list(trace)
        changed[1] -= 1
        changed[0] += 1
        sign, result = canonical(word[:slot] + (tuple(changed),) + word[slot + 1:])
        if sign:
            values[result] += sign
    return {word: value for word, value in values.items() if value}


def rational_kernel(matrix):
    reduced, rank = matrix.rref()
    pivots = [next(j for j in range(matrix.ncols()) if reduced[i, j])
              for i in range(rank)]
    free = [j for j in range(matrix.ncols()) if j not in pivots]
    columns = []
    for index in free:
        column = ['0'] * matrix.ncols()
        column[index] = '1'
        for row, pivot in enumerate(pivots):
            column[pivot] = str(-reduced[row, index])
        columns.append(column)
    kernel = fmpq_mat(columns).transpose() if columns else fmpq_mat(matrix.ncols(), 0)
    assert matrix * kernel == fmpq_mat(matrix.nrows(), len(free))
    return rank, kernel


def run(source, out):
    started = time.process_time()
    data = json.loads(gzip.decompress(source.read_bytes()))
    assert data['status'] == 'complete_exact_flavour_frame'
    basis = [tuple(map(tuple, word)) for word in data['full_basis']]
    record = {'status': 'running', 'source_flavour_frame': source.name,
              'source_flavour_frame_sha256': sha256(source.read_bytes()).hexdigest(),
              'full_basis': data['full_basis'], 'full_ordered_dimension': len(basis),
              'native_weight_dotted_first': data['native_weight_dotted_first'],
              'flavour_kernel_dimension': len(data['frame_coordinates']),
              'frame_coordinates': [], 'blocks': [],
              'use': 'Only the invariant source image. All balanced components remain in the full finite-relation matrix.'}
    for block in data['blocks']:
        dimension = block['expected_kernel_dimension']
        item = {'signature': block['signature'], 'input_indices': block['input_indices'],
                'flavour_kernel_dimension': dimension, 'free_coordinates': [], 'kernel': []}
        record['blocks'].append(item)
        if not dimension:
            item.update(dotted_raising_rank=0, expected_kernel_dimension=0)
            continue
        rows = {index: ['0'] * dimension for index in block['input_indices']}
        images = []
        for col, values in enumerate(block['kernel']):
            image = Counter()
            for index, value in values:
                rows[index][col] = value
                for word, coefficient in dotted_raising(basis[index]).items():
                    image[word] += Fraction(value) * coefficient
            images.append({word: value for word, value in image.items() if value})
        targets = sorted(set().union(*(set(image) for image in images)),
                         key=lambda word: tuple(map(key, word)))
        matrix = fmpq_mat([[str(image.get(word, 0)) for image in images]
                          for word in targets]) if targets else fmpq_mat(0, dimension)
        rank, kernel = rational_kernel(matrix)
        count = dimension - rank
        item.update(dotted_raising_rank=rank, expected_kernel_dimension=count,
                    dotted_raising_output_dimension=len(targets))
        if not count:
            continue
        reconstructed = fmpq_mat([rows[index] for index in block['input_indices']]) * kernel
        positions = {index: i for i, index in enumerate(block['input_indices'])}
        selected, selected_rows = [], []
        for index in sorted(positions, key=lambda i: (orientation_bound(basis[i]), i)):
            row = [str(reconstructed[positions[index], j]) for j in range(count)]
            if fmpq_mat(selected_rows + [row]).rank() > len(selected):
                selected.append(index)
                selected_rows.append(row)
                if len(selected) == count:
                    break
        assert len(selected) == count
        reconstructed = reconstructed * fmpq_mat(selected_rows).inv()
        assert all(reconstructed[positions[index], j] == int(i == j)
                   for i, index in enumerate(selected) for j in range(count))
        item['free_coordinates'] = selected
        item['kernel'] = [[[index, str(reconstructed[i, j])]
                           for i, index in enumerate(block['input_indices'])
                           if reconstructed[i, j]] for j in range(count)]
        record['frame_coordinates'].extend(selected)
    record.update(status='complete_exact_flavour_and_dotted_frame',
                  invariant_dimension=len(record['frame_coordinates']),
                  literal_permutation_bound=sum(orientation_bound(basis[index])
                                                for index in record['frame_coordinates']),
                  exact_dotted_residual_nonzeros=0,
                  cpu_seconds=time.process_time() - started,
                  code_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_bytes(gzip.compress(json.dumps(record, separators=(',', ':')).encode() + b'\n', mtime=0))
    print(json.dumps({key: record[key] for key in ('status', 'invariant_dimension',
                                                 'literal_permutation_bound', 'cpu_seconds')}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    run(args.source, args.out)
