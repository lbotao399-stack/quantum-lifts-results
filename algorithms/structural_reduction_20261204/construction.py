"""Complete generative third-page construction on the registered N=p+5 family."""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import json
import resource
import sys
import time

from bootstrap import HERE, ORIGINAL, native
native()
sys.path.insert(0, str(HERE.parent / 'native_solver_20261204'))
from flint import fmpq_mat
from source import Source, source_record
from linear import invariant_frame, ordered_words, finite_relations, solve_correction
from projectors import recipe as projector_recipe, terminal_certificate
from orthogonal_glueball_second_pair import second_dual
from orthogonal_glueball_adjoint_replay import parents
from orthogonal_glueball_first_pair import GHOSTS
from rank_four_lowered_replay import Q1d_multi, terminal
from mixed_incoming import so_canon
from so11_algebra import natural_leading_terms, permute_word
from third_images_native import check_adjoints


def compact(value):
    return json.dumps(value, sort_keys=True, separators=(',', ':')).encode() + b'\n'


def write(path, value):
    Path(path).write_bytes(compact(value))


def source_orbit(word, power):
    presentations = {}
    for permutation in permutations(range(3)):
        flavour = (-1) ** sum(a > b for i, a in enumerate(permutation) for b in permutation[i + 1:])
        for swap in (0, 1):
            sign, canonical = permute_word(word, permutation, swap)
            if not sign:
                return word, 0, (0, 1, 2), 0
            coefficient = sign * flavour * (-1) ** ((power - 3) * swap)
            if canonical in presentations and presentations[canonical][0] != coefficient:
                return min(presentations), 0, (0, 1, 2), 0
            presentations.setdefault(canonical, (coefficient, permutation, swap))
    representative = min(presentations)
    return representative, *presentations[representative]


def source_action(power, colours, record, corrected_dual):
    basis, frame, kernel, reconstruction = invariant_frame(power)
    ordered = ordered_words(basis, frame)
    all_parents = parents(set(ordered) | set(corrected_dual))
    grouped = defaultdict(list)
    forced_zero = 0
    for word in all_parents:
        representative, sign, permutation, swap = source_orbit(word, power)
        if not sign:
            forced_zero += 1
        else:
            inverse = tuple(permutation.index(i) for i in range(3))
            grouped[representative].append((inverse, swap))
    assert forced_zero + sum(map(len, grouped.values())) == len(all_parents)
    positions = {basis[index]: i for i, index in enumerate(frame)}
    third = len(frame)
    weights = {}
    for index, (representative, transformations) in enumerate(sorted(grouped.items())):
        image = Counter()
        for raw, coefficient in Q1d_multi(representative, colours, 'SO_odd').items():
            sign, canonical = so_canon(raw)
            if sign:
                image[canonical] += sign * coefficient
        values = Counter()
        for permutation, swap in transformations:
            # Q1 has determinant character det(flavour)*det(dotted).
            # Source flavour degree3 cancels it; the dotted power leaves
            # this explicit parity, which is nontrivial at odd p.
            character = (-1) ** ((power - 2) * swap)
            for word, coefficient in image.items():
                if not coefficient:
                    continue
                sign, target = permute_word(word, permutation, swap)
                if not sign:
                    continue
                sign *= character
                orientation, section = terminal(target)
                if orientation and section in positions:
                    values[positions[section]] += sign * orientation * coefficient
                values[third] -= sign * coefficient * corrected_dual.get(target, 0)
        values = {i: c for i, c in values.items() if c}
        if values:
            weights[representative] = values
        if (index + 1) % 1000 == 0:
            print('Complete quantum orbit actions', index + 1, 'of', len(grouped), flush=True)
    source = Source(record)
    totals, rows = Counter(), []
    maximum_core_length = 0
    from orthogonal_glueball_second_pair import S
    for index, (parent, values) in enumerate(sorted(weights.items())):
        inverse = natural_leading_terms(parent)
        for word in inverse:
            maximum_core_length = max(maximum_core_length,
                                      sum(len(trace) for trace in word if trace != S))
        value = sum(coefficient * source.coefficient(word) for word, coefficient in inverse.items())
        rows.append({'parent': parent, 'source_coefficient': str(value),
                     'weights': [[i, str(c)] for i, c in sorted(values.items())]})
        for i, c in values.items():
            totals[i] += c * value
        if (index + 1) % 200 == 0:
            print('Generated native source coefficients', index + 1, 'of', len(weights), flush=True)
    restricted = fmpq_mat([[str(totals[i])] for i in range(len(frame))])
    assert maximum_core_length <= 23, 'The proved bounded-core incidence envelope was exceeded.'
    full = kernel * restricted
    reconstruction['restricted_action'] = [str(totals[i]) for i in range(len(frame))]
    output = {'reconstruction': reconstruction,
              'complete_first_trace': [str(full[i, 0]) for i in range(len(basis))],
              'canonical_third_coordinate': str(totals[third]),
              'complete_parent_count': len(all_parents),
              'complete_parent_sha256': sha256(compact(all_parents)).hexdigest(),
              'action_orbit_count': len(grouped), 'forced_zero_parent_count': forced_zero,
              'source_orbit_count': len(weights), 'contraction_rows': rows,
              'all_weights_sha256': sha256(compact([[parent, [[i, str(c)] for i, c in sorted(row.items())]]
                                                    for parent, row in sorted(weights.items())])).hexdigest(),
              'source_coefficients_sha256': sha256(compact([[row['parent'], row['source_coefficient']]
                                                           for row in rows])).hexdigest(),
              'largest_active_source_core_length': maximum_core_length,
              'proved_uniform_active_source_core_bound': 23,
              'homotopy': 'Public tensor-natural average of all literal odd reversal primitives, with exact factor multiplicities.',
              'source_scalar_determinant_degree': 3,
              'source_dotted_determinant_degree': power - 3,
              'quantum_orbit_remaining_dotted_character': power - 2}
    return output


def construct(power, work):
    work = Path(work)
    colours = power + 5
    started, cpu = time.monotonic(), time.process_time()
    stages = []

    def stage(name, function):
        before, before_cpu = time.monotonic(), time.process_time()
        print(json.dumps({'stage': name, 'started': True}), flush=True)
        value = function()
        stages.append({'stage': name, 'wall_seconds': time.monotonic() - before,
                       'cpu_seconds': time.process_time() - before_cpu, 'exit_code': 0})
        print(json.dumps(stages[-1]), flush=True)
        return value

    record = stage('generate_complete_scalar_projector_and_source_recipe', lambda: source_record(power, colours))
    write(work / 'source.json', record)
    dual = stage('generate_both_complete_lower_adjoints', lambda: second_dual(colours, power))
    import orthogonal_glueball_adjoint_replay as adjoint
    import orthogonal_glueball_second_pair as second
    import mixed_incoming as traces
    from orthogonal_glueball_third_pair import decode
    adjoint_counts = stage('check_every_entering_adjoint_column',
                          lambda: check_adjoints(colours, power, dual, adjoint, second,
                                                 traces, Q1d_multi, terminal, decode))
    relations, corrected = stage('generate_all_56_complete_SFT_cores_and_descended_dual',
                                 lambda: finite_relations(power, colours, dual))
    write(work / 'relations.json', relations)
    action = stage('complete_covariant_source_action', lambda: source_action(power, colours, record, corrected))
    correction = stage('solve_full_first_continuation', lambda: solve_correction(relations, action['complete_first_trace']))
    projection = stage('generate_complete_whole_chain_and_dual_projector', lambda: projector_recipe(power))
    terminal_result = stage('complete_universal_terminal_certificate', lambda: terminal_certificate(power))
    phase, target = so_canon((GHOSTS,) * power)
    assert phase in (-1, 1)
    canonical = Fraction(action['canonical_third_coordinate'])
    if not canonical:
        raise ArithmeticError('The predeclared candidate has zero third coordinate; retain this failed attempt.')
    value = phase * canonical
    raw = canonical - Fraction(correction['finite_correction_pairing'])
    result = {'status': 'constructed_pending_independent_verification',
              'group': 'SO(' + str(colours) + ')', 'colours': colours, 'power': power, 'level': 6 * power,
              'task': 'Complete nonzero third differential into the original defining-trace S^p',
              'dual': dual, 'complete_adjoint_column_counts': adjoint_counts,
              'source_sha256': sha256((work / 'source.json').read_bytes()).hexdigest(),
              'relations_sha256': sha256((work / 'relations.json').read_bytes()).hexdigest(),
              'source_action': action, 'first_correction': correction,
              'whole_chain_and_dual_projection': projection,
              'terminal': terminal_result,
              'target_canonical_word': target, 'target_canonical_phase': phase,
              'canonical_target_definition': 'The internally canonical trace is Tr(lambda_- lambda_+); the original S is Tr(lambda_+ lambda_-).',
              'canonical_raw_third_pairing': str(raw),
              'canonical_finite_correction': correction['finite_correction_pairing'],
              'canonical_third_coordinate': str(canonical),
              'third_differential_in_original_S_convention': str(value),
              'chain': {'O0': 'The tensor-natural odd reversal primitive of the generated original Pfaffian coefficient.',
                        'O1': 'h(R-Q1 O0), with every R coefficient solved in first_correction.',
                        'O2': '-h(Q1 O1); every first-jet target has odd length2p+1 and zero stable section.',
                        'O3': '-h(Q1 O2); use the complete universal pure-target section certificate.',
                        'output': 'Apply the explicit finite singlet projector to every node.',
                        'executable_coefficient_oracle': 'oracle.NativeChain.coefficient and oracle.NativeChain.projected_coefficient',
                        'coefficient_oracle_sha256': sha256((HERE / 'oracle.py').read_bytes()).hexdigest(),
                        'output_size_scope': 'Finite operator DAG, complete quotient coordinates and complete universal verification. Arbitrary full expansion is not part of this output format.',
                        'identity': 'Q(O0+hbar O1+hbar^2 O2+hbar^3 O3)=(' + str(value) + ') hbar^3 S^p in the unchanged original trace convention.',
                        'all_homogeneous_freedom': 'Both complete descended adjoint identities annihilate every allowed lower correction contribution.',
                        'all_bare_higher_kernels': 'Every source/correction has total Taylor excess1, hence one second jet. On k+1 inputs there are at most k+2 scalar slots, less than3k for every k>=2.'},
              'scope': 'Whole native source/correction and lower-page target certificate; not a census of every source class.',
              'physical_scope': 'Native relative holomorphic supercharge convention; physical-operator comparison remains the attributed manuscript hypothesis.',
              'stages': stages, 'wall_seconds': time.monotonic() - started,
              'cpu_seconds': time.process_time() - cpu,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'answer_artifacts_read': False}
    write(work / 'certificate.json', result)
    return result
