#!/usr/bin/env python3
"""Generate every relation block, stopping only at its character dimension."""
from collections import defaultdict
import argparse
import hashlib
import json
from pathlib import Path
import random
import time

from generate import ROOT, HERE, native, RowSpace
from pfaffian import patterns, relation, singlet, dotted
import sp3_blocks
from flint import nmod_mat


def generate(rank, weight, length, output, limit=20000):
    start, cpu = time.monotonic_ns(), time.process_time_ns()
    assert weight[0] == weight[1] and weight[3:] == (0, 0)
    stable = sp3_blocks.dimensions(weight, length, length, native)
    finite = sp3_blocks.dimensions(weight, length, rank, native)
    all_contents = defaultdict(list)
    for content in native.contents(weight, length):
        all_contents[sp3_blocks.content_skeleton(content)].append(content)
    patterns_count = len(patterns(rank, length))
    recipes, polynomials, pivots, blocks, attempts = [], [], [], [], 0
    for block_id, key in enumerate(sorted(stable)):
        required = stable[key] - finite.get(key, 0)
        assert required >= 0
        space = RowSpace()
        rng = random.Random(20261204000 + 100 * rank + length + 1000003 * block_id)
        contents = all_contents[key]
        begin, used, zero, dependent = len(recipes), 0, 0, 0
        seen = set()
        while len(recipes) - begin < required and used < limit:
            content = contents[used % len(contents)]
            letters = list(content)
            rng.shuffle(letters)
            pattern = (used // len(contents)) % patterns_count
            used += 1
            signature = tuple(letters), pattern
            if signature in seen:
                continue
            seen.add(signature)
            raw = relation(tuple(letters), rank, pattern, native.canonical)
            projected = singlet(raw, weight[0], native.canonical)
            if not projected:
                zero += 1
                continue
            assert not dotted(projected, True, native.canonical)
            assert {sp3_blocks.skeleton(word) for word in projected} == {key}
            if not space.add(projected):
                dependent += 1
                continue
            polynomials.append(projected)
            recipes.append({'letters': [[a, b, list(theta)] for a, b, theta in letters],
                            'pattern': pattern, 'skeleton_block': block_id})
        attempts += used
        matrix = nmod_mat([[row.get(word, 0) for word in space.pivots] for row in polynomials[begin:]], space.prime)
        determinant = int(matrix.det()) if space.pivots else 1
        assert determinant
        pivots.extend(space.pivots)
        record = dict(skeleton=key, formal_dimension=stable[key], native_dimension=finite.get(key, 0),
                      required=required, generated=len(recipes)-begin, attempts=used,
                      zero_attempts=zero, dependent_attempts=dependent, duplicate_recipes=used-len(seen),
                      first_relation=begin, determinant=determinant)
        blocks.append(record)
        print(json.dumps(dict(stage='complete_block', length=length, block=block_id, **record)), flush=True)
        if record['generated'] != required:
            break
    required = sum(stable.values()) - sum(finite.values())
    determinant = 1
    for block in blocks:
        determinant = determinant * block['determinant'] % 1000003
    result = dict(
        schema='complete-symplectic-pfaffian-relations-v1',
        passed=len(recipes) == required, rank=rank, weight=weight, length=length,
        formal_dimension=sum(stable.values()), native_dimension=sum(finite.values()),
        required_relation_dimension=required, generated_relation_dimension=len(recipes),
        attempts=attempts, blocks=blocks, recipes=recipes, relations=native.export_rows(polynomials),
        minor=dict(prime=1000003, determinant=determinant,
                   coordinate_words=[native.encoded(word) for word in pivots]),
        proof='Every row is a dotted spin-zero component of the full symplectic Pfaffian rank identity. Separate nonzero minors saturate all formal-minus-native character dimensions; all multigrades are retained.',
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__), HERE/'generate.py', HERE/'pfaffian.py')},
        wall_ns=time.monotonic_ns()-start, cpu_ns=time.process_time_ns()-cpu)
    output.parent.mkdir(parents=True, exist_ok=True)
    native.save_json(output, result)
    print(json.dumps({k: result[k] for k in ('passed','formal_dimension','native_dimension','generated_relation_dimension','attempts','wall_ns','cpu_ns')}), flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rank',type=int,default=3)
    parser.add_argument('--weight',type=int,nargs=5,default=(3,3,5,0,0))
    parser.add_argument('--length',type=int,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--limit',type=int,default=20000)
    args=parser.parse_args()
    result=generate(args.rank,tuple(args.weight),args.length,args.out,args.limit)
    if not result['passed']:
        raise SystemExit(2)
