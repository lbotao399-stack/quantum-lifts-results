#!/usr/bin/env python3
"""Construct the registered complete finite formal pure-gaugino product table.

This is a formal-native result only.  The physical separated-product bridge
is explicitly unresolved and no L-F05 acceptance follows from this receipt.
"""
import argparse
from collections import Counter
from itertools import product
import json
from math import factorial
from pathlib import Path

from construct import traces, PHI, GHOSTS, Q1d_multi
from independent_anomaly import pure_canonical


def fate(n, power):
    if power >= n - 2:
        return 'tree_exact'
    if power > n // 2:
        return 'first_incoming_order_one'
    return 'Cartan_visible_survivor'


def verify_complete(rows):
    expected = {(n, a, b) for n in (7, 8, 9) for a in range(1, n - 2)
                for b in range(1, n - 2) if a + b <= n - 2}
    actual = [(row['defining_dimension'], row['left_power'], row['right_power']) for row in rows]
    assert len(actual) == len(set(actual)) and set(actual) == expected


def main(output):
    products = []
    triples = []
    outgoing = []
    for n in (7, 8, 9):
        for power in range(1, n - 1):
            sign, word = traces.so_canon((GHOSTS,) * power)
            independent_sign, independent_word = pure_canonical((GHOSTS,) * power)
            assert (sign, word) == (independent_sign, independent_word)
            assert not traces.q({word: sign}) and not Q1d_multi(word, n, 'SO_odd')
            outgoing.append({'defining_dimension': n, 'power': power,
                             'literal_tree_and_first_outgoing_zero': True,
                             'all_higher_outgoing_degree': '-3*n',
                             'Cartan_coefficient_on_distinct_pairs': factorial(power) if power <= n // 2 else 0,
                             'fate': fate(n, power)})
        for a in range(1, n - 2):
            for b in range(1, n - 2):
                if a + b > n - 2:
                    continue
                left_sign, left_word = traces.so_canon((GHOSTS,) * a)
                right_sign, right_word = traces.so_canon((GHOSTS,) * b)
                product_sign, product_word = traces.so_canon(left_word + right_word)
                target_sign, target_word = traces.so_canon((GHOSTS,) * (a + b))
                assert product_word == target_word
                assert left_sign * right_sign * product_sign == target_sign
                independent_sign, independent_word = pure_canonical(left_word + right_word)
                assert (product_sign, product_word) == (independent_sign, independent_word)
                products.append({'defining_dimension': n, 'left_power': a, 'right_power': b,
                                 'output_power': a + b, 'coefficient': 1,
                                 'all_positive_order_marked_graph_degree': '-3*n',
                                 'output_fate': fate(n, a + b)})
        for a, b, c in product(range(1, n - 2), repeat=3):
            if a + b + c <= n - 2:
                triples.append({'defining_dimension': n, 'powers': [a, b, c],
                                'both_associations_output_power': a + b + c,
                                'both_coefficients': 1,
                                'every_double_marked_homotopy_graph_degree': '-3*n-3'})
    verify_complete(products)
    assert len(products) == 46 and len(triples) == 65
    rejected_missing_row = False
    try:
        verify_complete(products[:-1])
    except AssertionError:
        rejected_missing_row = True
    assert rejected_missing_row
    result = {'status': 'complete_formal_native_table_physical_bridge_open',
              'products': products, 'associativity_triples': triples, 'outgoing_controls': outgoing,
              'product_rows': len(products), 'associativity_rows': len(triples),
              'missing_product_row_rejected': rejected_missing_row,
              'first_incoming_coefficients': [[7, 4, '-3'], [8, 5, '-9'], [9, 5, '-3'], [9, 6, '-12']],
              'first_incoming_evidence': ['source_p4.json.gz', 'source_p5.json.gz', 'source_p6.json.gz'],
              'native_graph_scope': 'Every positive marked-product and associativity-homotopy graph has negative component degree.',
              'tree_nilpotence_source': 'Witten hep-th/0302194, full classical SO(N) ring with S^(N-2)=0.',
              'survival_source': 'Full induced-page Cartan-image theorem, not the false bare-Q1 Cartan-vanishing assertion.',
              'unresolved': ['All-order identification of native normal products with the physical separated anti-chiral product.',
                             'Separate independent reconstruction of every polarized Pfaffian marker coefficient.'],
              'points_awarded': 0}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('formal_table', len(products), len(triples), 'physical_bridge_open', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    assert __debug__
    main(args.out)
