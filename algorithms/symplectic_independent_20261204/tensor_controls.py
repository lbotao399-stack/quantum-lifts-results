#!/usr/bin/env python3
"""Exact finite-matrix controls of the independently reconstructed tensors."""
import argparse
from functools import cache
import hashlib
import json
from pathlib import Path
import random
import time

from verify import inversion_sign, parity, reconstruct


def multiply(left, right):
    return tuple(tuple(sum(a * b for a, b in zip(row, column))
                       for column in zip(*right)) for row in left)


def check(rank, excess, pattern, odd_mode, seed):
    length, size = 2 * rank + 2 + excess, 2 * rank
    letters = tuple((index + 1, 0,
                     () if (odd_mode == 1 and index % 2 == 0
                            or odd_mode == 2 and index < 3) else (0,))
                    for index in range(length))
    relation = reconstruct(letters, rank, pattern)
    rng = random.Random(seed)
    matrices = {}
    for letter in letters:
        symmetric = [[0] * size for _ in range(size)]
        for i in range(size):
            for j in range(i, size):
                symmetric[i][j] = symmetric[j][i] = rng.randrange(-3, 4)
        # J = [[0,I],[-I,0]], J^-1=-J, X=J^-1 A.
        matrices[letter] = tuple(tuple(-symmetric[i + rank][j] if i < rank
                                       else symmetric[i - rank][j]
                                       for j in range(size)) for i in range(size))
    indices = {letter: index for index, letter in enumerate(letters)}

    @cache
    def trace(word):
        product = matrices[word[0]]
        for letter in word[1:]:
            product = multiply(product, matrices[letter])
        return sum(product[i][i] for i in range(size))

    def evaluate(word):
        odd_order = [indices[letter] for cycle in word for letter in cycle if parity(letter)]
        value = inversion_sign(odd_order)
        for cycle in word:
            value *= trace(cycle)
        return value

    values = {word: evaluate(word) for word in relation}
    result = sum(coefficient * values[word] for word, coefficient in relation.items())
    assert result == 0
    changed_word = next((word for word, value in values.items() if value), None)
    assert changed_word is not None, 'The control must detect coefficient corruption.'
    corrupted_result = result + values[changed_word]
    assert corrupted_result != 0
    return {'rank': rank, 'length': length, 'pattern': pattern, 'odd_mode': odd_mode,
            'seed': seed, 'complete_trace_terms': len(relation),
            'exact_matrix_residual': result,
            'changed_coefficient_residual': str(corrupted_result)}


def main(output):
    started = time.monotonic()
    rows = []
    for rank in (3, 4):
        for excess in (0, 1, 2):
            for pattern in range(3 if excess == 2 else 1):
                for odd_mode in (0, 1, 2):
                    row = check(rank, excess, pattern, odd_mode,
                                7300000 + 1000 * rank + 100 * excess + 10 * pattern + odd_mode)
                    rows.append(row)
                    print(rank, excess, pattern, odd_mode, row['complete_trace_terms'], flush=True)
    result = {'passed': True, 'exact_finite_matrix_cases': len(rows), 'checks': rows,
              'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'wall_seconds': round(time.monotonic() - started, 6),
              'scope': 'Controls supplement the exact Pfaffian tensor identity; finite evaluations are not the proof of polynomial zero.'}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    main(args.out)
