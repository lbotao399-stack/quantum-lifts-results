#!/usr/bin/env python3
"""Generate full finite symplectic relation spaces from a rank identity."""
from collections import Counter
import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'algorithms/native_solver_20261204'))
import sp3_native as native
from pfaffian import patterns, relation, singlet, dotted
from flint import nmod_mat


class RowSpace:
    def __init__(self, prime=1000003):
        self.prime = prime
        self.basis = {}
        self.pivots = []

    def add(self, row):
        p = self.prime
        row = {word: int(coefficient) % p for word, coefficient in row.items() if coefficient % p}
        while row:
            pivot = min(row)
            coefficient = row[pivot]
            if pivot not in self.basis:
                inverse = pow(coefficient, -1, p)
                self.basis[pivot] = {word: coefficient * inverse % p for word, coefficient in row.items()}
                self.pivots.append(pivot)
                return True
            for word, value in self.basis[pivot].items():
                changed = (row.get(word, 0) - coefficient * value) % p
                if changed:
                    row[word] = changed
                else:
                    row.pop(word, None)
        return False


def generate(rank, weight, length, output, limit=20000):
    started = time.monotonic_ns()
    assert weight[0] == weight[1] and weight[3:] == (0, 0)
    formal, generation = native.highest_weights(weight, length)
    rows = [row for group in formal.values() for row in group]
    actual = sum(native.dimensions(weight, length, rank).values())
    stable = sum(native.dimensions(weight, length, length).values())
    assert len(rows) == stable
    required = stable - actual
    contents = native.contents(weight, length)
    allowed = patterns(rank, length)
    print(json.dumps({'stage': 'dimensions', 'rank': rank, 'length': length,
                      'formal': stable, 'native': actual, 'relations_required': required,
                      'contents': len(contents), 'patterns': len(allowed)}), flush=True)
    basis, recipes, polynomials = RowSpace(), [], []
    rng = random.Random(20261204000 + 100 * rank + length)
    attempts, zero, duplicate = 0, 0, 0
    while len(recipes) < required and attempts < limit:
        content = contents[attempts % len(contents)]
        letters = list(content)
        rng.shuffle(letters)
        pattern = (attempts // len(contents)) % len(allowed)
        attempts += 1
        raw = relation(tuple(letters), rank, pattern, native.canonical)
        projected = singlet(raw, weight[0], native.canonical)
        if not projected:
            zero += 1
            continue
        assert not dotted(projected, True, native.canonical)
        if not basis.add(projected):
            duplicate += 1
            continue
        polynomials.append(projected)
        recipes.append({'letters': [[a, b, list(theta)] for a, b, theta in letters], 'pattern': pattern})
        if len(recipes) % 10 == 0 or len(recipes) == required:
            print(json.dumps({'stage': 'relations', 'rank': len(recipes), 'required': required,
                              'attempts': attempts, 'wall_ns': time.monotonic_ns() - started}), flush=True)
    minor = nmod_mat([[row.get(word, 0) for word in basis.pivots] for row in polynomials], basis.prime)
    determinant = int(minor.det()) if polynomials else 1
    assert determinant
    result = {
        'schema': 'complete-symplectic-pfaffian-relations-v1',
        'passed': len(recipes) == required,
        'rank': rank, 'weight': weight, 'length': length,
        'formal_dimension': stable, 'native_dimension': actual,
        'required_relation_dimension': required, 'generated_relation_dimension': len(recipes),
        'attempts': attempts, 'zero_attempts': zero, 'dependent_attempts': duplicate,
        'recipes': recipes, 'relations': native.export_rows(polynomials),
        'minor': {'prime': basis.prime, 'determinant': determinant,
                  'coordinate_words': [native.encoded(word) for word in basis.pivots]},
        'proof': 'Every generated row is the dotted spin-zero component of a full symplectic Pfaffian rank identity. The nonzero minor and independent formal/native characters prove equality with the entire finite relation space.',
        'source_sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), HERE / 'pfaffian.py')},
        'generation': generation, 'wall_ns': time.monotonic_ns() - started,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    native.save_json(output, result)
    print(json.dumps({k: result[k] for k in ('passed', 'formal_dimension', 'native_dimension', 'generated_relation_dimension', 'attempts', 'wall_ns')}), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rank', type=int, default=3)
    parser.add_argument('--weight', type=int, nargs=5, default=(3, 3, 5, 0, 0))
    parser.add_argument('--length', type=int, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--limit', type=int, default=20000)
    args = parser.parse_args()
    result = generate(args.rank, tuple(args.weight), args.length, args.out, args.limit)
    if not result['passed']:
        raise SystemExit(2)
