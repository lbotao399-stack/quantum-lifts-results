"""Exact finite catalogue bound used by the uniform original-log verifier."""
from itertools import product

from dressed_relations import DressedRelation, core_specs
from orthogonal_glueball_second_sources import MATRICES


def verify():
    specs = core_specs() + [{'pattern': (), 'indices': (),
                             'plus': (0, 1, 2), 'minus': (0, 1, 2)}]
    maximum = 0
    checked = 0
    for spec in specs:
        relation = DressedRelation(6, spec)
        for word in product(range(5), repeat=3):
            for end in range(2):
                count = 0
                for length in range(1, 4):
                    for matrix, mask, weight, used, bulk, coefficient in relation.catalog.get(word[:length], ()):
                        count += sum(abs(coefficient * value) for row, column, value in MATRICES[matrix]
                                     if row == end)
                maximum = max(maximum, count)
                checked += 1
        relation.clear()
    assert maximum <= 6
    assert 2 * 6 ** 23 < 1 << 63
    return {'catalogues': len(specs), 'prefix_and_matrix_state_checks': checked,
            'maximum_absolute_continuations': maximum,
            'uniform_allowed_core_length': 23,
            'uniform_raw_integer_bound': 2 * 6 ** 23,
            'signed64_safe': True,
            'reason': 'Every path consumes at least one position; the finite branching bound therefore bounds the absolute sum by2*6^length.'}


if __name__ == '__main__':
    print(verify())
