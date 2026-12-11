"""Complete finite literal controls and the full-weight spectator counterexample.

The reference catalogs enumerate every distinct permutation independently of
the inverse's compare-exchange construction. This is not a next-page run.
"""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import permutations, product
import argparse
import json
from pathlib import Path
import resource
import sys
import time


ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / 'algorithms/higher_lifts_20261211'))
from sorting_transpose import inverse_candidates, transpose, clear
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
from so11_oracle import NativeChain
from orthogonal_glueball_first_pair import PHI, GHOSTS
from orthogonal_glueball_second_pair import S, tree_split
from mixed_incoming import so_canon, q


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def full_catalog(contents):
    choices = []
    for content in contents:
        complete = set()
        for ordered in set(permutations(content)):
            sign, word = so_canon((ordered,))
            if sign:
                complete.add(word[0])
        choices.append(sorted(complete))
    complete = set()
    for traces in product(*choices):
        sign, word = so_canon(traces)
        if sign:
            complete.add(word)
    return sorted(complete)


def encode_transpose(value):
    return [[word, str(coefficient)] for word, coefficient in sorted(value.items())]


def run(out):
    require(not out.exists(), 'Preserve the previous finite transpose control')
    resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (120, 120))
    cpu, wall = time.process_time_ns(), time.monotonic_ns()
    sources = {}
    for module in tuple(sys.modules.values()):
        name = getattr(module, '__file__', None)
        if name:
            path = Path(name).resolve()
            if path.is_relative_to(ROOT) and path.suffix == '.py':
                sources[str(path.relative_to(ROOT))] = sha256(path.read_bytes()).hexdigest()
    oracle = 'algorithms/native_solver_20261204/so11_oracle.py'
    require(sources[oracle] == '4f4af70e27ea775e8db0a980bc1a0e9e220f110fca60fe18c130a9abdf3db2fa',
            'The historical active-trace-only inverse changed')
    proof_path = 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/SORTING_TRANSPOSE_CORRECTION.md'
    sources[proof_path] = sha256((ROOT / proof_path).read_bytes()).hexdigest()
    phi0, phi1, phi2 = PHI
    plus, minus = GHOSTS
    counter_contents = ((phi0, phi0, phi1, phi1), (phi0, phi0, phi2, phi2),
                        (phi1, phi1, phi2, phi2)) + (S,) * 6
    cases = [
        ('complete_full_weight_counterexample_contents', counter_contents),
        ('two_identical_even_parity_odd_traces', ((phi0, phi1, phi2),) * 2 + (S,) * 2),
        ('distinct_odd_trace_lengths', ((phi0, phi1, phi2), (phi0, phi0, phi1, plus, minus))),
        ('mixed_dotted_even_traces', ((phi0, phi1, plus, minus), (phi0, phi2, plus, minus))),
        ('repeated_odd_letter_termination', ((phi0, phi0, phi2, phi2), (phi0, phi1, plus, plus))),
        ('repeated_odd_parity_trace_contents', ((phi0, phi0, phi1, plus),) * 2),
        ('pure_bilinear_spectators', ((phi0, phi1, phi2, plus, minus),) + (S,) * 3),
    ]
    receipts, all_sources, all_parents, entries = [], 0, 0, 0
    for name, contents in cases:
        catalog = full_catalog(contents)
        require(catalog, 'A declared complete finite control has no nonzero native source')
        expected = defaultdict(dict)
        for source in catalog:
            homotopy, section = tree_split(source)
            target = defaultdict(Fraction, {source: Fraction(1)})
            for word, coefficient in section.items():
                target[word] -= coefficient
            target = {word: coefficient for word, coefficient in target.items() if coefficient}
            require(q(homotopy) == target, 'A complete literal homotopy identity failed')
            for parent, coefficient in homotopy.items():
                expected[parent][source] = coefficient
        rows = []
        for parent, row in sorted(expected.items()):
            candidates = inverse_candidates(parent)
            require(set(row) <= set(candidates), 'The candidate inventory omitted a literal preimage')
            actual = transpose(parent)
            require(actual == row, 'The exact full transpose differs from its complete finite forward matrix')
            rows.append({'parent': parent, 'candidate_count': len(candidates),
                         'complete_transpose': encode_transpose(actual)})
            entries += len(actual)
        receipts.append({'name': name, 'complete_trace_contents': contents,
                         'complete_native_source_catalog': catalog,
                         'complete_source_count': len(catalog), 'complete_parent_count': len(expected),
                         'complete_forward_and_transpose_rows': rows,
                         'all_exact_homotopy_identities_passed': True,
                         'all_complete_inverse_rows_equal': True})
        all_sources += len(catalog)
        all_parents += len(expected)
        clear()
    raw_source = ((phi0, phi1, phi0, phi1), (phi0, phi2, phi0, phi2),
                  (phi1, phi1, phi2, phi2)) + (S,) * 6
    source_sign, source = so_canon(raw_source)
    parent_sign, parent = so_canon(((phi0, phi0, phi1, phi1),
        (phi0, (0, 0, (0, 2)), phi2), (phi1, phi1, phi2, phi2)) + (S,) * 6)
    homotopy, section = tree_split(source)
    old = NativeChain.inverse_tree_candidates(parent)
    new = transpose(parent)
    require(source_sign == parent_sign == 1 and homotopy[parent] == -1
            and source not in old and len(old) == 2 and new[source] == -1,
            'The explicit inherited-inverse counterexample changed')
    weight = tuple(sum((letter[axis] if axis < 2 else letter[2].count(axis - 2))
                       for trace in source for letter in trace) for axis in range(5))
    require(weight == (6, 6, 4, 4, 4), 'The exact counterexample has a different native weight')
    after = {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in sources}
    require(after == sources, 'A native source changed during the complete finite control')
    result = {'schema': 'complete-literal-sorting-transpose-control-v1', 'passed': True,
        'status': 'passed_complete_finite_transpose_controls_with_inherited_counterexample',
        'source_snapshot_before': sources, 'source_snapshot_after': after,
        'complete_control_cases': len(cases), 'complete_sources_checked': all_sources,
        'complete_parent_rows_checked': all_parents, 'exact_nonzero_transpose_entries_checked': entries,
        'cases': receipts,
        'counterexample': {'native_weight_dotted_first': weight, 'source': source,
            'source_canonical_sign': source_sign, 'parent': parent, 'parent_canonical_sign': parent_sign,
            'exact_tree_split_coefficient': '-1', 'old_inverse_candidates': old,
            'full_literal_tree_split': encode_transpose(homotopy),
            'full_literal_ordered_section': encode_transpose(section),
            'old_inverse_omits_source': True, 'corrected_complete_transpose': encode_transpose(new),
            'unchanged_historical_oracle_path': oracle, 'unchanged_historical_oracle_sha256': sources[oracle]},
        'new_inverse_completeness_proved_by_finite_tests_alone': False,
        'new_inverse_structural_proof_path': 'research-roadmap/unified/reviews/2026-12-11-higher-lifts/SORTING_TRANSPOSE_CORRECTION.md',
        'native_grade_four_adjoint_constructed': False, 'finite_relation_descent_checked': False,
        'higher_differential_decision': False, 'performance_gate_claim': False,
        'processor_nanoseconds': time.process_time_ns() - cpu,
        'elapsed_nanoseconds': time.monotonic_ns() - wall,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'scope': 'Complete literal finite catalogs for both homotopy branches, repeated spectators, repeated odd letters and the exact full-weight omission counterexample. The general inverse is justified by its separate structural proof. No full grade-four or higher-page calculation is claimed.'}
    with out.open('x') as stream:
        json.dump(result, stream, indent=2)
        stream.write('\n')
    print(json.dumps({key: result[key] for key in ('status', 'complete_control_cases',
        'complete_sources_checked', 'complete_parent_rows_checked', 'exact_nonzero_transpose_entries_checked',
        'processor_nanoseconds', 'peak_rss_kib')}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    run(parser.parse_args().out)
