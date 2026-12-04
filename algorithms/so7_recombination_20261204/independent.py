#!/usr/bin/env python3
"""Independently recompute every Wick matrix by graph traversal.

The main engine uses union-find.  This engine builds the covariance graph
and traverses every connected component.  All raw matrix hashes, not only
the harmonic norms, must agree.  The SO covariance is independently
checked entry by entry using all 21 compact generators.
"""
import wick
from channel import *
import ctypes
import subprocess


def compact_generators():
    # T=i A/sqrt(2); the real integer matrices A contain one oriented edge.
    matrices = []
    for i in range(7):
        for j in range(i + 1, 7):
            matrix = np.zeros((7, 7), dtype=np.int64)
            matrix[i, j] = 1
            matrix[j, i] = -1
            matrices.append(matrix)
    for i, j, k, l in product(range(7), repeat=4):
        actual = sum(int(a[i, j]) * int(a[k, l]) for a in matrices)
        expected = int(i == k and j == l) - int(i == l and j == k)
        assert actual == expected
    # Sum tr([T_A,T_B][T_A,T_C])=-5 delta_BC.  Four factors of i/sqrt(2)
    # give the exact common factor 1/4 in this integer calculation.
    casimir = []
    for b in matrices:
        row = []
        for c in matrices:
            value = sum(int(np.trace((a @ b - b @ a) @ (a @ c - c @ a))) for a in matrices)
            row.append(fmpq(value, 4))
        casimir.append(row)
    assert fmpq_mat(casimir) == -5 * fmpq_mat([[int(i == j) for j in range(21)] for i in range(21)])
    return {'covariance_entries': 7**4, 'compact_generators': 21,
            'casimir_entries': 21**2, 'adjoint_casimir': '5'}


def main():
    compact = compact_generators()
    source = HERE / 'wick_independent.cpp'
    target = HERE / 'wick_independent.so'
    subprocess.run(['c++', '-O3', '-std=c++17', '-shared', '-fPIC', str(source), '-o', str(target)], check=True)
    library = ctypes.CDLL(str(target))
    library.wick_gram.argtypes = [ctypes.c_int]*3+[ctypes.c_void_p]*5
    library.wick_gram.restype = ctypes.c_int
    library.wick_cache_size.restype = ctypes.c_uint64
    wick.LIB = library
    records = []
    for name in ('source', 'source_incoming', 'source_outgoing', 'target', 'target_incoming',
                 'whole_source_5', 'whole_source_6', 'whole_target_6', 'whole_target_7'):
        data = read(HERE / (name + '.json.gz'))
        rows = import_rows(data['rows'])
        matrix, receipt = wick.gram(rows, label='independent ' + name)
        assert matrix == import_matrix(data['gram'])
        assert receipt == data['receipt']
        records.append({'sector': name, 'dimension': len(rows), 'rank': matrix.rank(),
                        'raw_profiles': len(receipt), 'all_raw_hashes_equal': True})
        library.wick_clear_cache()
    primary = read(HERE / 'primary_receipt.json')
    primary_rows = import_rows(primary['complete_target_primary_equation_images'])
    primary_matrix, primary_receipt = wick.gram(primary_rows, label='independent whole target primary equation')
    assert primary_matrix == import_matrix(primary['complete_target_primary_equation_gram'])
    assert primary_receipt == primary['complete_target_primary_equation_wick_receipt']
    glueball_row = import_rows([primary['pure_glueball_special_image']])[0]
    glueball_matrix, glueball_receipt = wick.gram([glueball_row], label='independent glueball primary exclusion')
    assert str(glueball_matrix[0, 0]) == primary['pure_glueball_special_norm']
    assert glueball_receipt == primary['pure_glueball_special_wick_receipt']
    for check in primary['partner_special_generators']:
        row = import_rows([check['polynomial']])[0]
        matrix, receipt = wick.gram([row], label='independent special generator')
        assert matrix[0, 0] == 0
        assert receipt == check['wick_receipt']
    write(HERE / 'independent_receipt.json', {'passed': True,
        'method': 'Every raw Wick matrix by bit-set covariance-graph traversal; primary images also checked.',
        'compact_colour': compact, 'complete_matrices': records,
        'special_primary_images': 6})
    print('Independent full Wick and compact-colour verification passed.', flush=True)


if __name__ == '__main__':
    main()
