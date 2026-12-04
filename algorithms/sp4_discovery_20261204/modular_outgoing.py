#!/usr/bin/env python3
"""Complete finite outgoing elimination without resident polynomial packets.

All matrix entries and all kernel relations are retained.  Streaming native
integer constructors avoid temporary Python object arrays; this is solely
an exact storage change, never a selected-column or sampled-rank shortcut.
"""
import argparse
import gc
from pathlib import Path
import resource
import time

import numpy as np
from flint import nmod_mat

from construct_omega import PRIME, load, native, output


def matrix(values, prime):
    values = np.asarray(values)
    assert values.ndim == 2
    return nmod_mat(values.shape[0], values.shape[1], (int(x) for x in values.flat), prime)


def rank_minor(values, prime):
    columns = native.pivots(matrix(values, prime))
    if not columns:
        return {'rank': 0, 'rows': [], 'columns': [], 'determinant': 1}
    rows = native.pivots(matrix(values[:, columns].T, prime))
    determinant = int(matrix(values[np.ix_(rows, columns)], prime).det())
    assert len(rows) == len(columns) and determinant
    return {'rank': len(rows), 'rows': rows, 'columns': columns,
            'determinant': determinant}


def relations(values, finite, prime, free=None):
    basis, columns = finite['rows'], finite['columns']
    if free is None:
        free = sorted(set(range(len(values))) - set(basis))
    if not free:
        return np.zeros((0, len(values)), dtype=np.int64), free
    square = matrix(values[np.ix_(basis, columns)].T, prime)
    rhs = matrix(values[np.ix_(free, columns)].T, prime)
    solved = square.solve(rhs)
    del square, rhs
    result = np.zeros((len(free), len(values)), dtype=np.int64)
    result[np.arange(len(free)), free] = 1
    result[:, basis] = -np.asarray(solved.tolist(), dtype=np.int64).T % prime
    del solved
    check = matrix(result, prime) * matrix(values, prime)
    assert not any(check.entries()), 'A complete outgoing kernel relation failed.'
    return result, free


def build(work):
    work = Path(work)
    start = time.process_time(); wall = time.monotonic()
    values_path = work / 'selected_outgoing.npy'
    values = np.load(values_path, mmap_mode='r')
    assert values.shape == (4687, 5516)
    pins = {'selected_outgoing.npy': native.sha256(values_path),
            'selected_outgoing.provenance.json': native.sha256(work / 'selected_outgoing.provenance.json')}
    finite_path = work / 'finite_outgoing_rank.json'
    if finite_path.exists():
        record = load(finite_path)
        assert record['fresh_input_sha256'] == pins
        finite = record['minor']
    else:
        finite = rank_minor(values, PRIME)
        output(finite_path, {'minor': finite, 'prime': PRIME,
                            'fresh_input_sha256': pins,
                            'code_sha256': native.sha256(Path(__file__))})
    print({'stage': 'complete_finite_outgoing_rank', 'rank': finite['rank'],
           'self_cpu_seconds': time.process_time() - start,
           'ru_maxrss_kib_not_aggregate': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}, flush=True)
    kernel, free = relations(values, finite, PRIME)
    np.save(work / 'finite_outgoing_relations.npy', kernel, allow_pickle=False)
    output(work / 'finite_outgoing_relations.json', {
        'passed': True, 'prime': PRIME, 'minor': finite, 'free_rows': free,
        'kernel_shape': list(kernel.shape),
        'every_outgoing_coordinate_of_every_kernel_row_checked': True,
        'fresh_input_sha256': pins,
        'relations_sha256': native.sha256(work / 'finite_outgoing_relations.npy'),
        'self_cpu_seconds': time.process_time() - start,
        'wall_seconds': time.monotonic() - wall,
        'ru_maxrss_kib_not_aggregate': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'code_sha256': native.sha256(Path(__file__))})
    print({'stage': 'complete_finite_outgoing_kernel', 'kernel_rows': len(free),
           'self_cpu_seconds': time.process_time() - start,
           'ru_maxrss_kib_not_aggregate': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir', type=Path, required=True)
    args = parser.parse_args()
    build(args.workdir)
