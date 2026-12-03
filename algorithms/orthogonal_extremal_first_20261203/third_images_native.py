"""Generate the third raw pairings with one complete shared source oracle.

The input is the native target power and colour dimensions.  Both lower
adjoints and all their entering columns are generated, never supplied.  The
ordered source is the explicit polarized-Pfaffian/reversal formula.  Finite
correction selection is a separate linear solve, not an input to this file.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import argparse
import json
import resource
import sys
import time


def check_adjoints(colours, power, record, adjoint, second, traces, Q1d_multi, terminal, decode):
    dual = {decode(w): Fraction(c) for w, c in record['scores']}
    pure = (second.S,) * power
    first = {w: Fraction(second.first_score(colours, w)) for w in second.predecessors([pure])
             if second.first_score(colours, w)}
    target_sign, target = terminal(pure)
    counts = []
    for order, upper, lower in ((1, first, {pure: 1}), (2, dual, first)):
        columns = second.tree_columns(upper) | set(adjoint.parents(lower, active_even=False))
        for column in columns:
            image = Fraction()
            for raw, c in Q1d_multi(column, colours, 'SO_odd').items():
                if order == 1:
                    sign, word = terminal(raw)
                    if sign and word == target:
                        image += target_sign * sign * c
                else:
                    sign, word = traces.so_canon(raw)
                    if sign:
                        image -= sign * c * first.get(word, 0)
            classical = sum(c * upper.get(word, 0) for word, c in traces.q({column: 1}).items())
            assert image == classical, (colours, order, column, image, classical)
        counts.append(len(columns))
    return counts


def run(drivers, out, colours=(11, 14), power=6, page=3, block=80):
    if not __debug__:
        raise RuntimeError('Assertions are required.')
    sys.path.insert(0, str(Path(drivers).resolve()))
    import orthogonal_glueball_adjoint_replay as adjoint
    import orthogonal_glueball_second_pair as second
    import mixed_incoming as traces
    from source_projector_native import generate, ordered_source
    from orthogonal_glueball_third_pair import decode
    from rank_four_lowered_replay import Q1d_multi, terminal
    started = time.monotonic()
    cpu = time.process_time()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    records, duals, parent_sets, counts = {}, {}, {}, {}
    for n in colours:
        records[n] = second.second_dual(n, power)
        counts[n] = check_adjoints(n, power, records[n], adjoint, second, traces, Q1d_multi, terminal, decode)
        duals[n] = {decode(w): Fraction(c) for w, c in records[n]['scores']}
        parent_sets[n] = set(adjoint.parents(duals[n]))
        print('Generated dual', n, len(duals[n]), 'complete adjoint columns', counts[n], flush=True)
        out.with_name('second-native-' + str(n) + '.json').write_text(json.dumps(records[n], indent=2) + '\n')
    parents = sorted(set().union(*parent_sets.values()))
    source_record = generate([power,power,0,0,0],page,min(colours))
    assert source_record['generated_singlet_dimension'] == 1
    out.with_name('source-native.json').write_text(json.dumps(source_record,indent=2)+'\n')
    relation = ordered_source(source_record)

    @lru_cache(None)
    def coefficient(word):
        return relation.coefficient(word)

    totals = {n: Fraction() for n in colours}
    blocks = []
    nonzero = {n: 0 for n in colours}
    for start in range(0, len(parents), block):
        end = min(start + block, len(parents))
        local = {n: Fraction() for n in colours}
        hits = {n: 0 for n in colours}
        hashes = {n: sha256() for n in colours}
        for parent in parents[start:end]:
            weights = {}
            for n in colours:
                if parent not in parent_sets[n]:
                    weights[n] = Fraction()
                    continue
                value = Fraction()
                for raw, c in Q1d_multi(parent, n, 'SO_odd').items():
                    sign, word = traces.so_canon(raw)
                    if sign:
                        value -= sign * c * duals[n].get(word, 0)
                weights[n] = value
            if not any(weights.values()):
                continue
            source = sum(c * coefficient(word) for word, c in adjoint.leading_terms(parent).items())
            if source:
                for n, value in weights.items():
                    if value:
                        hits[n] += 1
                        local[n] += value * source
                        hashes[n].update((json.dumps([parent, str(value), str(source)], separators=(',', ':')) + '\n').encode())
        for n in colours:
            totals[n] += local[n]
            nonzero[n] += hits[n]
        blocks.append({'range': [start, end], 'values': {str(n): str(local[n]) for n in colours},
                       'hits': {str(n): hits[n] for n in colours},
                       'sha256': {str(n): hashes[n].hexdigest() for n in colours}})
        payload = {'power': power, 'source_marker_order': page,
                   'source_pfaffian_degree': relation.pf_degree,
                   'source_normalization': 'Original determinant differential and defining orthogonal trace.',
                   'colours': {str(n): {'dual_support': len(duals[n]),
                                        'complete_adjoint_columns': counts[n],
                                        'complete_inverse_parents': len(parent_sets[n]),
                                        'raw_third_coordinate': str(totals[n]),
                                        'nonzero_parent_contributions': nonzero[n]} for n in colours},
                   'shared_parent_count': len(parents), 'processed_parent_count': end,
                   'source_oracle_queries': coefficient.cache_info().currsize,
                   'complete': end == len(parents), 'blocks': blocks,
                   'wall_seconds': time.monotonic() - started,
                   'cpu_seconds': time.process_time() - cpu,
                   'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   'scope': 'Raw third pairing before the independently solved finite relation correction.',
                   'input_scope': 'Native mathematical kernels and source formulas; no saved dual, source vector, correction or pairing.'}
        out.write_text(json.dumps(payload, indent=2) + '\n')
        print('Parents', end, 'of', len(parents), 'values', {n: str(v) for n, v in totals.items()}, flush=True)
    return payload


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--drivers', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--colours', type=int, nargs='+', default=[11, 14])
    parser.add_argument('--power', type=int, default=6)
    parser.add_argument('--page', type=int, default=3)
    args = parser.parse_args()
    run(args.drivers, args.out, args.colours, args.power, args.page)
