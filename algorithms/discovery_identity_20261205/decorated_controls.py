#!/usr/bin/env python3
"""Exact generic adjoint-substitution and projection controls, no target scan."""
from pathlib import Path
import json
import time

import decorated_pfaffian as decorated
import pfaffian_controls as controls
native = decorated.native


def run():
    started, results = time.monotonic_ns(), []
    for rank in (3, 4):
        length = 2 * rank + 4
        for odd in (0, 1, 2, length // 2, length):
            letters = tuple((i + 1, 0, () if i < odd else (0,)) for i in range(length))
            for kind in ('trace-product-pfaffian', 'cubic-pfaffian', 'double-commutator-pfaffian'):
                if kind == 'trace-product-pfaffian':
                    inputs, extra = letters[:-2], {'trace': letters[-2:]}
                elif kind == 'cubic-pfaffian':
                    ordered = letters[:3]
                    placeholder = decorated._fresh(letters, sum(native.is_ferm(letter) for letter in ordered) % 2)
                    inputs = (placeholder,) + letters[3:]
                    extra = {'placeholder': placeholder, 'ordered': ordered}
                else:
                    pairs = (letters[:2], letters[2:4])
                    placeholders = [decorated._fresh(letters,
                        sum(native.is_ferm(letter) for letter in pair) % 2, index)
                        for index, pair in enumerate(pairs)]
                    inputs = tuple(placeholders) + letters[4:]
                    extra = {'substitutions': [{'placeholder': placeholder, 'left': pair[0], 'right': pair[1]}
                                              for placeholder, pair in zip(placeholders, pairs)]}
                sign, pair_word = native.canonical(tuple(tuple(inputs[j:j + 2]) for j in range(0, len(inputs), 2)))
                assert sign
                recipe = {'kind': kind, 'pair_word': native.encoded(pair_word), **extra}
                row = decorated.reconstruct(rank, recipe)
                assert row
                projection = decorated.reconstruct(rank, recipe, rank + 1)
                assert projection == {word: value for word, value in row.items() if len(word) >= rank + 1}
                value = controls.evaluate(row, controls.matrices(rank, letters, 51721), letters)
                assert value == 0
                results.append({'rank': rank, 'odd_slots': odd, 'kind': kind,
                    'terms': len(row), 'projected_terms': len(projection), 'exact_exterior_value': value})
    result = {'passed': True, 'controls': results, 'target_computations': 0,
        'producer_sha256': native.sha256(__file__),
        'decorated_source_sha256': native.sha256(Path(__file__).with_name('decorated_pfaffian.py')),
        'wall_ns': time.monotonic_ns() - started}
    native.save_json(Path(__file__).with_name('DECORATED_CONTROLS.json'), result)
    print(json.dumps({'passed': True, 'exact_controls': len(results), 'wall_ns': result['wall_ns']}))


if __name__ == '__main__':
    run()
