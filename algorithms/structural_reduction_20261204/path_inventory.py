"""Complete sorted SFT path cores at ghost-capacity defect at most two.

This is combinatorial metadata, not a differential/cohomology computation.
The full raw relation functional may use these sorted cores ONLY after
proving the finite-ideal straightening and preceding-adjoint hypotheses.
Scalar order is not restricted to two; the amplitude implementation in this
packet currently is. All returned labels are original native path labels.
"""
from itertools import combinations, product


PATTERNS = (
    ('pm', 'pm'), ('pm', 'ss'), ('ps', 'ms'), ('pm', 'ps'),
    ('pm', 'ms'), ('pms',), ('pm',), ('closed',),
)


def raw_quadratic_ghost_species():
    """Auxiliary indices0,1,2 are H,E,F; index3 is the identity."""
    return tuple((word, auxiliary) for word in ('pp', 'mm', 'pm')
                 for auxiliary in range(3 if word in ('pp', 'mm') else 4))


def exceptional_specs():
    """All 56 components; precisely the public specs(6) order."""
    for pattern in PATTERNS:
        nplus = 4 - sum('p' in kind or kind == 'closed' for kind in pattern)
        nminus = 4 - sum('m' in kind or kind == 'closed' for kind in pattern)
        if not 0 <= nplus <= 3 or not 0 <= nminus <= 3:
            continue
        scalar_slots = sum(kind.count('s') for kind in pattern if kind != 'closed')
        for indices in product(range(3), repeat=scalar_slots + int('pms' in pattern)):
            for plus in combinations(range(3), nplus):
                for minus in combinations(range(3), nminus):
                    yield {'pattern': pattern, 'indices': indices,
                           'plus': plus, 'minus': minus}


def inventory(power, scalar_order, colours):
    """Complete finite path inventory in its explicitly stated theorem range."""
    if scalar_order < 1 or power - scalar_order < 4:
        raise ValueError('This inventory uses at least four ghosts of each dotted component.')
    length = 2 * power + scalar_order
    ordinary_edges = length - colours - 1
    ghost_count = 2 * (power - scalar_order)
    defect = 6 + 2 * ordinary_edges - ghost_count
    if defect > 2:
        raise ValueError('Defect exceeds two; these 56 templates are not complete there.')
    extra = power - scalar_order - 4
    rows = []
    for index, spec in enumerate(exceptional_specs()):
        core_edges = sum(len(kind) - 1 if kind != 'closed' else 2
                         for kind in spec['pattern'])
        pfaffian_degree = length - core_edges - extra
        if pfaffian_degree <= colours:
            continue
        rows.append({'native_core_index': index, 'spec': spec,
                     'additional_identical_pm_paths': extra,
                     'scalar_determinant_order': scalar_order,
                     'pfaffian_degree': pfaffian_degree,
                     'finite_relation': True})
    return {'power': power, 'scalar_order': scalar_order, 'colours': colours,
            'first_jet_length': length, 'ordinary_edges': ordinary_edges,
            'required_ghost_count': ghost_count, 'maximum_ghost_count': 6 + 2 * ordinary_edges,
            'ghost_capacity_defect': defect,
            'complete_in_stated_theorem_range': True,
            'rows': rows,
            'raw_repeatable_species': raw_quadratic_ghost_species(),
            'sorted_repeatable_species': [('pm', 3)],
            'amplitude_or_cohomology_result': False,
            'required_hypotheses': [
                'Orthogonal SFT spans the whole reflection-even relation ideal.',
                'Every local path-sorting primitive remains a finite SFT relation.',
                'The preceding full first-jet relation weight is zero, or the previous adjoint descends on it.',
                'The current adjoint satisfies its complete Q0/Q1 recurrence.',
                'The whole dual chain is projected to the relevant flavour and dotted invariant sector.'
            ]}
