"""Prepare all four-ghost Ward constraints in the unchanged native basis.

Only literal linear equations are used. No projection is constructed.
The old native Lie table and scalar character engine are shared inputs.
"""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    native_path = ROOT/'algorithms/f4_seventh_extension_20261212/prepare.py'
    character_path = HERE/'character.py'
    native = module('f4_native_ghost4', native_path)
    character = module('f4_character_ghost4', character_path)
    native.audit()
    c = native.c
    assert c.low[3, 0] & c.low[4, 0] == c.low[3, 0]
    extra = c.low[4, 0] ^ c.low[3, 0]
    assert extra.bit_count() == 1
    scalar = Counter()
    for cycle, coefficient in character.schur((3, 3, 3)).items():
        for label, multiplicity in character.decomp((0, 0, 0, 0), cycle).items():
            scalar[label] += coefficient * multiplicity
    assert all(value >= 0 and value.denominator == 1 for value in scalar.values())
    scalar = {key: int(value) for key, value in scalar.items() if value}
    with (args.output/'colour.dat').open('w') as stream:
        def out(*values):
            print(*values, file=stream)
        for i in c.data['raising'] + c.data['lowering']:
            out(i)
        for weight in native.weights:
            out(*weight)
        for i in range(52):
            for j in range(52):
                out(len(c.br[i][j]), *[a for k, value in c.br[i][j].items() for a in (k, value)])
                out(c.metric.get((i, j), 0), native.integer(2*c.inverse.get((i, j), 0)))
        for mask in (c.low[3, 0], c.low[4, 0], c.low[4, 0]):
            out(mask, *native.coords(c.weight(mask)))
        lowest = c.weight(c.low[3, 0])
        for weight in c.weights:
            beta = native.add(lowest, weight)
            out(native.integer(72-c.scalar_product(beta, native.sub(beta, c.rho2))))
        for positive in sorted(c.positive, key=lambda i: c.weights[i]):
            out(positive, c.opposite[positive])
    records = [{'weight': list(label), 'scalar_copies': copies}
               for label, copies in sorted(scalar.items())]
    with (args.output/'types.dat').open('w') as stream:
        print(len(records), file=stream)
        for row in records:
            print(*row['weight'], row['scalar_copies'], file=stream)
    receipt = {
        'native_basis': 'original 52-dimensional F4 Lie algebra and trace metric',
        'scalar_shape': [3, 3, 3],
        'four_ghost_highest_weight': [0, 0, 2, 1],
        'three_ghost_highest_weight': [0, 0, 2, 0],
        'three_ghost_lowest_word': list(native.items(c.low[3, 0])),
        'four_ghost_lowest_word': list(native.items(c.low[4, 0])),
        'extra_colour': extra.bit_length()-1,
        'scalar_types': records,
        'scalar_copy_sum': sum(scalar.values()),
        'input_sha256': {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (native_path, character_path,
                                      native_path.with_name('native.b64'))},
        'output_sha256': {name: hashlib.sha256((args.output/name).read_bytes()).hexdigest()
                          for name in ('colour.dat', 'types.dat')},
        'scope': 'Complete input preparation; no ghost constraint rank or lift decision yet.',
        'score_claim': 0,
    }
    (args.output/'preparation.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps({k: receipt[k] for k in ('three_ghost_lowest_word',
                     'four_ghost_lowest_word', 'extra_colour', 'scalar_copy_sum')}))
    print('scalar_types', len(records), flush=True)

if __name__ == '__main__':
    main()
