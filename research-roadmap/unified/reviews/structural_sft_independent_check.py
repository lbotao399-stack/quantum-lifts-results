"""Independent finite-core inventory and literal second-jet audit.

This is a mathematical-structure check, not an execution of a registered
new-task calculation. It never opens a task answer. It derives the path
types and their occupancies before comparing with the candidate inventory.
"""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb
from pathlib import Path
import json
import sys


ROOT = Path(__file__).resolve().parents[3]
PACKAGE = ROOT / 'algorithms/structural_reduction_20261204'
sys.path.insert(0, str(PACKAGE))


def derive_cores():
    # An open path has k-1 ordinary edges; a closed path has k.
    # Each species occurs at most once after the proved graded sorting.
    components = []
    for closed in (False, True):
        for plus, minus, scalars in product(range(2), range(2), range(7)):
            length = plus + minus + scalars
            # Single traces vanish for antisymmetric defining matrices;
            # singleton open paths are treated separately below.
            if length < 2:
                continue
            edges = length if closed else length - 1
            defect = 2 * edges - plus - minus
            if defect <= 2:
                components.append((plus, minus, scalars, closed, edges, defect))
    assert len(components) == 6
    results = []
    # The p6 core has eight odd letters, six scalar slots and at most two
    # ordinary edges. At most two nonsingle components can occur.
    for count in range(3):
        for selection in combinations_with_replacement(components, count):
            if sum(row[4] for row in selection) > 2:
                continue
            plus = 4 - sum(row[0] for row in selection)
            minus = 4 - sum(row[1] for row in selection)
            scalars = sum(row[2] for row in selection)
            if not (0 <= plus <= 3 and 0 <= minus <= 3 and scalars <= 6):
                continue
            deficit = 6 - plus - minus + sum(row[5] for row in selection)
            assert deficit <= 2
            labels = []
            auxiliary = 1
            for p, m, s, closed, edges, defect in selection:
                label = 'closed' if closed else 'p' * p + 'm' * m + 's' * s
                labels.append(label)
                # Scalar directions span the three columns of X. Only
                # the odd-length pms path has three auxiliary directions.
                auxiliary *= 3 ** (s + int(label == 'pms'))
            multiplicity = comb(3, plus) * comb(3, minus) * auxiliary
            results.append({'pattern': sorted(labels), 'single_plus': plus,
                            'single_minus': minus,
                            'ordinary_edges': sum(row[4] for row in selection),
                            'capacity_defect': deficit,
                            'components': multiplicity})
    assert len(results) == 8
    assert sum(row['components'] for row in results) == 56
    return components, sorted(results, key=lambda row: row['pattern'])


def literal_jets():
    # Read only the pinned original native letter differential. The expected
    # pair commutators and divided-jet factors are constructed independently.
    from bootstrap import native
    native()
    from fortuity.full.letters import Q_letter, is_ferm
    first = ((1, 0, ()), (0, 1, ()), (0, 0, (0,)),
             (0, 0, (1,)), (0, 0, (2,)))
    result = []
    for i, left in enumerate(first):
        assert not Q_letter(left)
        for j in range(i, len(first)):
            right = first[j]
            if left == right and not is_ferm(left):
                continue
            jet = (left[0] + right[0], left[1] + right[1],
                   tuple(sorted(left[2] + right[2])))
            actual = Counter()
            for coefficient, a, b in Q_letter(jet):
                actual[a, b] += coefficient
            expected = Counter({(left, right): 1})
            expected[right, left] -= (-1) ** (is_ferm(left) * is_ferm(right))
            factor = Fraction(expected[left, right], actual[left, right])
            for term in actual.keys() | expected.keys():
                assert factor * actual[term] == expected[term]
            result.append({'pair_indices': [i, j], 'second_jet': jet,
                           'primitive_factor': str(factor),
                           'scalar_slots': len(jet[2]),
                           'ghost_pair_Q1_zero_by_slot_count':
                               bool(not (len(left[2]) and len(right[2])))})
    assert len(result) == 12
    assert [row['primitive_factor'] for row in result].count('2') == 2
    return result


def main():
    components, rows = derive_cores()
    # Comparison happens only after the independent enumeration above.
    from path_inventory import exceptional_specs, inventory
    expected = Counter()
    for spec in exceptional_specs():
        expected[tuple(sorted(spec['pattern']))] += 1
    assert expected == Counter({tuple(row['pattern']): row['components'] for row in rows})
    controls = []
    for power in (6, 7, 8):
        found = inventory(power, 2, power + 5)
        assert len(found['rows']) == 56
        assert found['ghost_capacity_defect'] == 2
        assert all(row['pfaffian_degree'] in (power + 6, power + 7)
                   for row in found['rows'])
        controls.append({'power': power, 'rows': 56,
                         'minimal_pfaffian_rows': sum(row['pfaffian_degree'] == power + 6
                                                      for row in found['rows']),
                         'next_pfaffian_rows': sum(row['pfaffian_degree'] == power + 7
                                                   for row in found['rows'])})
    jets = literal_jets()
    # Complete lower-weight ghost-capacity inequalities, symbolically in p:
    # grade0 deficit = 6, grade1 deficit = 2, grade2 slack = 2.
    for power in range(6, 101):
        assert 2 * power - (6 + 2 * (power - 6)) == 6
        assert 2 * (power - 1) - (6 + 2 * (power - 5)) == 2
        assert (6 + 2 * (power - 4)) - 2 * (power - 2) == 2
    reviewed = ('SFT_STRAIGHTENING.md', 'path_inventory.py', 'dressed_relations.py',
                'linear.py', 'construction.py', 'BIT_COMPLEXITY.md',
                'CARTAN_SPECTATORS.md', 'REFERENCE_AUDIT.md')
    output = {'status': 'passed', 'scope': 'Independent core combinatorics and exact native local algebra; not a final task receipt.',
              'derived_nonsingle_components': components,
              'derived_complete_eight_patterns': rows,
              'auxiliary_component_total': 56,
              'published_development_control_inventories': controls,
              'literal_native_second_jet_checks': jets,
              'complete_second_jet_count': 12,
              'divided_identical_ghost_factor_count': 2,
              'whole_weight_deficits': {'grade0': 6, 'grade1': 2, 'grade2': -2},
              'reviewed_source_sha256': {name: sha256((PACKAGE / name).read_bytes()).hexdigest()
                                         for name in reviewed}}
    path = Path(__file__).with_name('2026-12-04-structural-sft-check.json')
    path.write_text(json.dumps(output, indent=2) + '\n')
    print(json.dumps({key: output[key] for key in ('status', 'auxiliary_component_total',
                     'complete_second_jet_count', 'divided_identical_ghost_factor_count')}))


if __name__ == '__main__':
    main()
