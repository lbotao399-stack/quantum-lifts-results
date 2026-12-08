"""Complete labelled terminal trace recipes, with no native sampled input."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'f4_action_completion_20261204'))
from trace_partition_bounds import partitions, symmetric_character, symmetric_trace_factors, multiply
sys.path.insert(0, str(HERE.parent / 'f4_complete_action_20261204'))
from native_jets import canonical_product
from literal_trace import validate_recipe


def cases():
    rows = []
    for lengths in partitions(14):
        if min(lengths) < 2:
            continue
        cycle_index = {(): Fraction(1)}
        for length, count in Counter(lengths).items():
            cycle_index = multiply(cycle_index, symmetric_trace_factors(length, count))
        if any(sum(cycles) != 14 for cycles in cycle_index):
            raise ArithmeticError('the complete fourteen-slot space is required')
        value = sum(coefficient * symmetric_character((4, 4, 4, 2), cycles)
                    for cycles, coefficient in cycle_index.items())
        if value.denominator != 1 or value < 0:
            raise ArithmeticError((lengths, value))
        rows.append({'trace_lengths': list(lengths), 'upper_bound': int(value)})
    return rows


def recipes(count, seed):
    positive = [row for row in cases() if row['upper_bound']]
    if count < len(positive):
        raise ValueError('every positive trace partition must receive a recipe')
    total = sum(row['upper_bound'] for row in positive)
    remaining = count - len(positive)
    quotas = [1 + remaining * row['upper_bound'] // total for row in positive]
    order = sorted(range(len(positive)),
                   key=lambda i: (-(remaining * positive[i]['upper_bound'] % total), i))
    for i in order[:count - sum(quotas)]:
        quotas[i] += 1
    rng = random.Random(seed)
    emitted = Counter()
    seen = set()
    result = []
    for k in range(1, count + 1):
        active = [i for i in range(len(positive)) if emitted[i] < quotas[i]]
        case = max(active, key=lambda i: (k * quotas[i] - count * emitted[i], -i))
        lengths = positive[case]['trace_lengths']
        duplicate = False
        # A finite cap makes small partition cases reproducible even if every
        # formal trace monomial has already been generated. A retained repeated
        # row remains an actual cochain and can never increase the measured rank.
        for attempt in range(256):
            slots = list(range(14))
            rng.shuffle(slots)
            traces = []
            start = 0
            for length in lengths:
                traces.append(tuple((slot,) for slot in slots[start:start + length]))
                start += length
            groups, phase = validate_recipe(tuple(traces))
            canonical, sign = canonical_product(groups)
            if sign and canonical not in seen:
                seen.add(canonical)
                break
        else:
            duplicate = True
        emitted[case] += 1
        result.append({'index': len(result), 'trace_lengths': lengths, 'case': case,
                       'traces': traces, 'formal_duplicate_or_zero': duplicate})
    return result


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('--bounds', type=Path, required=True)
    args = parser.parse_args()
    rows = cases()
    result = {'schema': 'f4-terminal-trace-partition-bounds-v1',
              'ordinary_Taylor_highest_weight': [4, 4, 4, 2],
              'total_slots': 14, 'complete_native_dimension': 704,
              'rows': rows, 'universal_upper_bound': sum(x['upper_bound'] for x in rows),
              'scope': 'Universal trace upper bounds only; no F4 spanning assertion or native evaluation.'}
    args.bounds.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'positive_cases': sum(bool(x['upper_bound']) for x in rows),
                      'universal_upper_bound': result['universal_upper_bound']}))
