#!/usr/bin/env python3
"""Build every complete native singlet frame and its physical SO(7) Gram."""
from wick import *


def main():
    sectors = [('source', (0,0,3,3,3), 8),
               ('source_incoming', (0,0,3,3,3), 7),
               ('source_outgoing', (0,0,3,3,3), 9),
               ('target', (1,1,2,2,2), 8),
               ('target_incoming', (1,1,2,2,2), 7)]
    records = []
    for name, weight, length in sectors:
        blocks, raw = basis(weight, length)
        rows = [row for degree in sorted(blocks) for row in blocks[degree]]
        matrix, receipt = gram(rows, label=name)
        write(HERE / (name + '.json.gz'), {'rows': export_rows(rows),
              'gram': export_matrix(matrix), 'receipt': receipt})
        records.append({'name': name, 'native_weight': list(weight), 'length': length,
                        'raw_trace_words': raw, 'stable_highest_dimension': len(rows),
                        'finite_dimension': matrix.rank(),
                        'fermion_subspace_dimensions': {str(k): len(v) for k,v in blocks.items()}})
        LIB.wick_clear_cache()
    write(HERE / 'frames_receipt.json', {'passed': True, 'sectors': records})


if __name__ == '__main__':
    main()
