"""Deterministic complete-case one-third-jet trace recipe bank.

Character upper bounds allocate the trial; only an order-904 native minor
would prove the selected recipes span the actual invariant cochain space.
"""
from collections import Counter
from pathlib import Path
import json
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'f4_action_completion_20261204'))
sys.path.insert(0, str(HERE.parent / 'f4_complete_action_20261204'))
from trace_partition_bounds import (partitions, marked_trace_cycle_index,
                                   symmetric_trace_factors, multiply, symmetric_character)
from literal_trace import validate_recipe
from native_jets import canonical_product


def case_bounds():
    result = []
    for lengths in partitions(12):
        if min(lengths) < 2:
            continue
        for marked in sorted(set(lengths)):
            term = marked_trace_cycle_index(marked - 1)
            remaining = Counter(lengths)
            remaining[marked] -= 1
            for length, count in remaining.items():
                term = multiply(term, symmetric_trace_factors(length, count))
            assert all(sum(cycles) == 11 for cycles in term)
            values = []
            for shape in ((4, 3, 3, 1), (3, 3, 3, 2)):
                value = sum(coefficient * symmetric_character(shape, cycles) for cycles, coefficient in term.items())
                assert value.denominator == 1 and value >= 0
                values.append(int(value))
            result.append({'trace_lengths': list(lengths), 'marked_trace_length': marked,
                           'Pieri_multiplicities': values, 'upper_bound': sum(values)})
    assert len(result) == 42 and sum(row['upper_bound'] for row in result) == 2346
    assert next(row for row in result if row['trace_lengths'] == [12])['Pieri_multiplicities'] == [594, 226]
    return result


def recipes(count, seed):
    all_cases = case_bounds()
    cases = [(index, row) for index, row in enumerate(all_cases) if row['upper_bound']]
    total = sum(row['upper_bound'] for index, row in cases)
    quotas = [count * row['upper_bound'] // total for index, row in cases]
    order = sorted(range(len(cases)), key=lambda i: (-(count * cases[i][1]['upper_bound'] % total), i))
    for i in order[:count - sum(quotas)]:
        quotas[i] += 1
    rng = random.Random(seed)
    seen = set()
    emitted = Counter()
    answer = []
    for k in range(1, count + 1):
        active = [i for i in range(len(cases)) if emitted[i] < quotas[i]]
        choice = max(active, key=lambda i: (k * quotas[i] - count * emitted[i], -i))
        case_index, case = cases[choice]
        marked = case['marked_trace_length']
        while True:
            slots = list(range(14))
            rng.shuffle(slots)
            third = tuple(slots[:3])
            first = [(slot,) for slot in slots[3:]]
            rng.shuffle(first)
            marked_tokens = [third] + first[:marked - 1]
            rng.shuffle(marked_tokens)
            traces = [tuple(marked_tokens)]
            offset = marked - 1
            remaining = list(case['trace_lengths'])
            remaining.remove(marked)
            for length in remaining:
                traces.append(tuple(first[offset:offset + length]))
                offset += length
            groups, phase = validate_recipe(tuple(traces))
            normalized, sign = canonical_product(groups)
            if sign and normalized not in seen:
                seen.add(normalized)
                break
        emitted[choice] += 1
        answer.append({'index': len(answer), 'trace_lengths': case['trace_lengths'],
                       'marked_trace_length': marked, 'case': case_index, 'traces': traces})
    return answer, all_cases


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--count', type=int, default=8192)
    parser.add_argument('--seed', type=int, default=202612052)
    args = parser.parse_args()
    bank, cases = recipes(args.count, args.seed)
    args.output.write_text(json.dumps({'recipes': bank, 'cases': cases}, separators=(',', ':')) + '\n')
    print(json.dumps({'recipes': len(bank), 'cases': len(cases), 'universal_bound_sum': 2346}))
