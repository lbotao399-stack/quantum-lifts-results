#!/usr/bin/env python3
"""Small algebra/convention controls; never generate an identity or search ranks."""
import ast
import collections
import hashlib
import itertools
import json
from pathlib import Path
import random
import types
from functools import lru_cache

HERE = Path(__file__).resolve().parent
P = 1000003
SUBSETS = tuple(sorted(s for k in range(1, 4)
                       for s in itertools.combinations(range(3), k)))


def load_functions(path, names, namespace):
    tree = ast.parse(path.read_text())
    body = [node for node in tree.body
            if isinstance(node, ast.FunctionDef) and node.name in names]
    assert {node.name for node in body} == names
    exec(compile(ast.Module(body=body, type_ignores=[]), str(path), 'exec'), namespace)


def exterior_product(x, y):
    """Independent bit-mask exterior algebra; basis 1, eta1, eta2, eta1eta2."""
    out = [0] * 4
    for a, va in enumerate(x):
        for b, vb in enumerate(y):
            if a & b:
                continue
            inversions = sum(1 for i in range(2) for j in range(2)
                             if (a >> i) & 1 and (b >> j) & 1 and i > j)
            out[a | b] += (-1) ** inversions * va * vb
    return tuple(v % P for v in out)


def run():
    augmented = HERE / 'augmented_identity_rank.py'
    packed = HERE / 'packed_rank.py'
    namespace = {'P': P, 'POINTS': 4, 'CARTAN_RANK': 6,
                 'random': random, 'lru_cache': lru_cache,
                 'engine': types.SimpleNamespace(SUBSETS=SUBSETS)}
    load_functions(augmented, {'assignments', 'multiply', 'trace_values',
                              'word_values', 'cartan_values'}, namespace)
    namespace['CARTAN'] = namespace['assignments']()
    unit = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    for x in unit:
        for y in unit:
            assert namespace['multiply'](x, y) == exterior_product(x, y)

    native = {'SUBSETS': SUBSETS, 'INDEX': {s: i for i, s in enumerate(SUBSETS)},
              'PARITY': tuple((len(s) + 1) % 2 for s in SUBSETS),
              'combinations': itertools.combinations, 'lru_cache': lru_cache}
    load_functions(packed, {'letter_splits', 'trace_canonical', 'canonical'}, native)
    for code in range(7):
        terms = collections.Counter()
        for a, b, coefficient in native['letter_splits'](code):
            if a > b:
                coefficient *= (-1) ** (native['PARITY'][a] * native['PARITY'][b])
                a, b = b, a
            terms[(a, b)] += coefficient
        # Exact integer symbolic cancellation in the free supercommutative ring.
        assert not any(terms.values())
        for point in namespace['CARTAN']:
            for colour in range(6):
                out = [0] * 4
                for a, b, coefficient in native['letter_splits'](code):
                    product = exterior_product(point[a][colour], point[b][colour])
                    for k in range(4):
                        out[k] += coefficient * product[k]
                assert all(v % P == 0 for v in out)

    trace_checks = 0
    for length in range(1, 5):
        for sequence in itertools.product(range(7), repeat=length):
            trace = bytes(sequence)
            factor, canonical = native['trace_canonical'](trace)
            actual = namespace['trace_values'](trace)
            target = namespace['trace_values'](canonical) if factor else ((0, 0, 0, 0),) * 4
            assert actual == tuple(tuple(factor * x % P for x in v) for v in target)
            trace_checks += 1

    product_checks = 0
    traces = [bytes(t) for t in itertools.product(range(7), repeat=2)]
    for a in traces:
        for b in traces:
            factor, canonical = native['canonical']((a, b))
            actual = namespace['word_values']((a, b))
            target = namespace['word_values'](canonical) if factor else (0, 0, 0, 0)
            assert actual == tuple(factor * x % P for x in target)
            product_checks += 1

    return {'schema': 'augmented-cartan-convention-controls-v1',
            'augmented_sha256': hashlib.sha256(augmented.read_bytes()).hexdigest(),
            'packed_sha256': hashlib.sha256(packed.read_bytes()).hexdigest(),
            'verifier_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'exterior_basis_products': 16,
            'exact_formal_letter_Q0_cancellations': 7,
            'point_colour_Q0_cancellations': 168,
            'trace_canonical_checks': trace_checks,
            'two_trace_product_checks': product_checks,
            'rank_search_performed': False, 'passed': True}


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
