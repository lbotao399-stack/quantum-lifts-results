"""Prepare every native S222 deletion input and every adjoint coupling."""
import argparse
from collections import Counter
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scalar-work', type=Path, required=True)
    parser.add_argument('--frame', type=Path, required=True)
    parser.add_argument('--ghost-map-work', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    native = load('scalar_deletion_native', ROOT / 'algorithms/f4_seventh_extension_20261212/prepare.py')
    old = load('scalar_deletion_small_kernel', HERE.parent / 'ghost_deletion/prepare.py')
    c = native.c
    scalar_path = args.scalar_work / 'scalar-kernels.json'
    source = json.loads(scalar_path.read_text())
    frame = json.loads(args.frame.read_text())
    assert source['all_reconstructions_succeeded'] and not source['unreconstructed']
    assert source['frame_sha256'] == sha256(args.frame.read_bytes()).hexdigest()
    assert len(source['records']) == 53 and sum(x['scalar_copies'] for x in source['records']) == 202

    def adjoint_power(colour, root, count):
        result = {colour: 1}
        for _ in range(count):
            out = Counter()
            for a, coefficient in result.items():
                for b, value in c.br[root][a].items():
                    out[b] += coefficient * value
            result = {a: value for a, value in out.items() if value}
        return result

    plans, targets = [], set()
    for record in source['records']:
        label = tuple(record['weight'])
        couplings = []
        candidates = sorted({native.add(label, weight) for weight in native.weights
                             if min(native.add(label, weight)) >= 0})
        for output in candidates:
            colours = [i for i, weight in enumerate(native.weights) if native.add(label, weight) == output]
            equations = {}
            for column, colour in enumerate(colours):
                for simple, root in enumerate(c.data['raising']):
                    for b, value in adjoint_power(colour, root, label[simple] + 1).items():
                        equations.setdefault((simple, b), [0] * len(colours))[column] += value
            columns = old.kernel(list(equations.values()), len(colours))
            couplings.append({'output_weight': list(output), 'dimension': len(columns),
                              'seed_rows': {str(i): [v[k] for v in columns] for k, i in enumerate(colours)}})
            if columns:
                targets.add(output)
        plans.append({'weight': list(label), 'source_scalar_columns': record['scalar_copies'],
                      'adjoint_couplings': couplings})
    targets = sorted(targets)
    for name in ('colour.dat', 'casimir.dat', 'primes.json'):
        (args.out / name).write_bytes((args.ghost_map_work / name).read_bytes())
    with (args.out / 'target-types.dat').open('w') as stream:
        print(len(targets), file=stream)
        for label in targets:
            print(*label, file=stream)
    with (args.out / 'source-rational.dat').open('w') as stream:
        print(len(source['records']), file=stream)
        for record in source['records']:
            print(*record['weight'], record['scalar_copies'], len(record['seed_rows']), file=stream)
            for mask, values in record['seed_rows'].items():
                print(mask, *values, file=stream)

    needed = {node for query in frame['wedge_coordinates'] for node, value in query['terms']}
    pending = list(needed)
    while pending:
        node = pending.pop()
        parent = frame['nodes'][node]['parent']
        if parent >= 0 and parent not in needed:
            needed.add(parent)
            pending.append(parent)
    with (args.out / 'frame.dat').open('w') as stream:
        print(len(needed), max(needed) + 1, file=stream)
        for node in sorted(needed):
            record = frame['nodes'][node]
            print(node, record['branch'], record['parent'], record['root'], file=stream)
        print(len(frame['wedge_coordinates']), file=stream)
        for query in frame['wedge_coordinates']:
            print(query['square_branch'], query['colour'], len(query['terms']), file=stream)
            for node, value in query['terms']:
                print(node, value, file=stream)
    plan = {'source_records': plans, 'target_weights': [list(x) for x in targets],
            'square_types': frame['square_types'], 'cube_types': frame['cube_types'],
            'source_sha256': sha256(scalar_path.read_bytes()).hexdigest(),
            'frame_sha256': sha256(args.frame.read_bytes()).hexdigest(),
            'source_types': 53, 'source_columns': 202, 'complete_native_wedge_queries': 104,
            'frame_nodes_used_with_all_ancestors': len(needed),
            'nonzero_adjoint_couplings': sum(c['dimension'] > 0 for r in plans for c in r['adjoint_couplings']),
            'adjoint_coupling_copies': sum(c['dimension'] for r in plans for c in r['adjoint_couplings']),
            'score_claim': 0}
    (args.out / 'plan.json').write_text(json.dumps(plan, indent=2) + '\n')
    print(json.dumps({k: v for k, v in plan.items() if k not in ('source_records', 'target_weights')}))
    print('target_types', len(targets))


if __name__ == '__main__':
    main()
