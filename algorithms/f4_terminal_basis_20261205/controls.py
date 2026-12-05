"""Complete comparison with the unchanged integer terminal-opening reference."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time
import numpy as np
from batched_terminal import BatchedTerminal, HERE
from opened_terminal import OpenedTerminal


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError('existing controls are immutable')
    started = time.process_time_ns()
    recipes = json.loads((HERE.parent / 'f4_complete_action_20261204/pilot-receipt.json').read_text())['recipes']
    recipes = [row for row in recipes if row['jet_content'] == 'first_only' and row['index'] in (0, 1)]
    seeds = [202612042, 202612081]
    records = []
    for prime in (1009, 1013):
        engine = BatchedTerminal(seeds, prime, args.library, cache_size=6000)
        for recipe in recipes:
            coordinates, sources = engine.evaluate(recipe['traces'])
            for point, seed in enumerate(seeds):
                oracle = OpenedTerminal(seed, prime)
                reference = oracle.evaluate(recipe['traces'])
                oracle.clear()
                if coordinates[point].tolist() != reference['first_jet_coordinates'] or int(sources[point]) != reference['source']:
                    raise ArithmeticError((prime, seed, recipe['index']))
                records.append({'prime': prime, 'seed': seed, 'recipe_index': recipe['index'],
                                'complete_coordinates': coordinates[point].tolist(), 'source': int(sources[point]),
                                'native_gauge_checks': reference['gauge_tangent_checks'],
                                'all_208_coordinates_identical': True})
        engine.close()
    paths = [HERE/'batched_terminal.py', HERE/'controls.py',
             HERE.parent/'f4_native_checkpoint_20261204/terminal/opened_terminal.py',
             HERE.parent/'f4_complete_source_20261205/native_batch.py',
             HERE.parent/'f4_complete_source_20261205/native_words.cpp']
    result = {'schema': 'f4-terminal-batch-controls-v1', 'passed': True,
              'complete_coordinate_comparisons': len(records)*208, 'source_comparisons': len(records),
              'rows': records, 'source_sha256': {str(p.relative_to(HERE.parent)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
              'CPU_ns': time.process_time_ns()-started,
              'peak_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
              'scope': 'Disclosed correctness controls, not a new basis or performance benchmark.'}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('passed','complete_coordinate_comparisons','source_comparisons','CPU_ns','peak_rss_bytes')}))


if __name__ == '__main__':
    main()
