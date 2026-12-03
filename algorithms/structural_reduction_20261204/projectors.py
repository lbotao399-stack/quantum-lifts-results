"""Finite whole-chain projector and universal terminal certificate metadata."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from bootstrap import native
native()
from singlet_chain_projection import partitions, project, casimir


def recipe(power):
    output = {}
    for kind, size, degrees in (
            ('flavour', 3, (0, 3, 6, 9)),
            ('dotted', 2, tuple(2 * (power - 3 + i) for i in range(4)))):
        rows = []
        for degree in degrees:
            for shape in partitions(degree, size):
                value = size * sum(n * (n + size - 1 - 2 * i) for i, n in enumerate(shape)) - degree * degree
                assert value >= 0
                rows.append({'degree': degree, 'partition': shape, 'casimir_eigenvalue': value})
        positive = sorted({row['casimir_eigenvalue'] for row in rows if row['casimir_eigenvalue']})
        for row in rows:
            value = Fraction(1)
            for eigenvalue in positive:
                value *= 1 - Fraction(row['casimir_eigenvalue'], eigenvalue)
            assert value == int(row['casimir_eigenvalue'] == 0)
            row['projector_eigenvalue'] = str(value)
        output[kind] = {'all_partitions': rows, 'nonzero_eigenvalues': positive,
                        'factor_recipe': [['identity_minus_casimir_divided_by', n] for n in positive]}
    from orthogonal_glueball_second_pair import S
    target = (S,) * power
    assert not casimir({target: Fraction(1)}, 'flavour')
    assert not casimir({target: Fraction(1)}, 'dotted')
    assert project({target: Fraction(1)}, output) == {target: Fraction(1)}
    return {'complete_partition_inventory': output, 'target_fixed': True,
            'chain_operator_DAG': [
                {'coefficient_order': order,
                 'native_charges': [power - 3 + order, power - 3 + order,
                                    3 - order, 3 - order, 3 - order],
                 'length': 2 * power + 2 - order,
                 'input': 'Generated native O' + str(order),
                 'output': 'Apply every generated flavour factor and then every dotted factor.'}
                for order in range(4)],
            'dual_scope': 'Apply the same finite flavour/dotted projector to the whole lower dual chain. All tested finite rows are flavour singlets and cover balanced dotted weights.',
            'normalization': 'Original defining trace, divided jets and Q; source primitive is the explicitly tensor-natural average of literal reversal primitives.',
            'representative_statement': 'No equality to the old unprojected canonical-homotopy cohomology representative is assumed.'}


def terminal_certificate(power):
    from terminal_commutators import audit_rules
    from orthogonal_glueball_second_pair import tree_split, S
    from rank_four_lowered_replay import Q1d_multi
    controls = audit_rules()
    target = (S,) * power
    primitive, section = tree_split(target)
    assert not primitive and section == {target: 1}
    assert not Q1d_multi(target, power + 5, 'SO_odd')
    return {'power': power, 'complete_by_universal_word_identity': True,
            'native_second_jet_pair_checks': controls,
            'target_section_exact': True,
            'identity': 'For every first-jet trace word, Q0 h(word)=word-section(word); odd reversal and adjacent graded sorting telescope literally.',
            'pure_target_quotient': 'A sorted even pure-ghost trace contains each ghost at most once, hence it is the original bilinear S. Every complete pure-target section is a multiple of S^p.',
            'terminal_positive_kernels': 'Every terminal primitive has zero scalar flavour slots; Q1 and every bare higher kernel vanish on the entire terminal correction space.',
            'no_enumerated_binary_word_substitution': True}
