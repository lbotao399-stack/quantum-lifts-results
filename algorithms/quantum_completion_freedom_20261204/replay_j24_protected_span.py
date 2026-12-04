"""Construct and independently replay 129 protected product directions.

Run with the restored source tree and immutable manifest from the previous
quantum_ring_strict_audit_20261204 release. --rebuild additionally regenerates
the explicit highest-weight graviton product recipes from scratch.
The independent replay expands each factor as an actual graded-symmetrized
trace, checks all raising actions, and computes the integer Cartan determinant
using a separate partition-of-factors algorithm. Every factor's full quantum
closure is checked: Q0=Q1=0 literally, and Qn=0 for n>=2 by flavour degree.
"""
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import sys
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, required=True)
    parser.add_argument('--source-manifest', type=Path, required=True)
    parser.add_argument('--rebuild', action='store_true')
    args = parser.parse_args()
    source = args.source_root.resolve()
    manifest = json.loads(args.source_manifest.read_text())
    assert manifest['source_commit'] == '9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9'
    records = {r['path']: r for r in manifest['files']}
    for path, record in records.items():
        local = source / path
        assert local.is_file() and hashlib.sha256(local.read_bytes()).hexdigest() == record['sha256'], path
    for directory in sorted({str((source / path).parent) for path in records if path.endswith('.py')}):
        sys.path.append(directory)
    from trace_descent import action, settings
    import mixed_incoming as m
    import sp3_omega_products as build
    import sp3_omega_product_replay as replay
    settings()
    here = Path(__file__).resolve().parent
    recipes_path = here / 'j24_protected_129_recipes.json.gz'
    started = time.monotonic()
    if args.rebuild:
        build.run(6, recipes_path, 129, (2, 2, 4, 1, 1), 8, 3)
    replay.run(recipes_path, here / 'j24_protected_cartan_replay.json')
    data = json.loads(gzip.decompress(recipes_path.read_bytes()))
    products = {tuple(map(tuple, product)) for row in data['highest_weight_recipes'] for product, coefficient in row}
    factors = sorted({factor for product in products for factor in product})
    factor_receipts = []
    for factor in factors:
        polynomial = replay.trace_factor(factor)
        assert not m.q(polynomial)
        assert not action(polynomial, 1, 6, 'Sp')
        weight = build.weight(factor)
        assert min(weight[2:]) < 2
        factor_receipts.append({'specification': factor, 'native_weight': weight,
                                'trace_terms': len(polynomial), 'Q0_terms': 0, 'Q1_terms': 0,
                                'higher_orders_excluded_by_minimum_flavour_degree': min(weight[2:])})
    used = set()
    for module in list(sys.modules.values()):
        filename = getattr(module, '__file__', None)
        if filename is None:
            continue
        path = Path(filename).resolve()
        if path.is_relative_to(source):
            relative = str(path.relative_to(source))
            assert relative in records, relative
            assert hashlib.sha256(path.read_bytes()).hexdigest() == records[relative]['sha256']
            used.add(relative)
    cartan = json.loads((here / 'j24_protected_cartan_replay.json').read_text())
    receipt = {
        'source_repository': manifest['repository'], 'source_commit': manifest['source_commit'],
        'native_weight': [2, 2, 4, 1, 1], 'length': 8,
        'protected_product_rank_over_Q': 129,
        'all_orders_factor_closure': True,
        'all_orders_product_closure': 'Uses the manuscript marked-product derivation theorem',
        'recipes': len(data['highest_weight_recipes']), 'distinct_products': len(products),
        'distinct_factors': len(factors), 'factor_checks': factor_receipts,
        'exact_cartan_determinant': cartan['determinant'],
        'exact_cartan_determinant_residues': cartan['determinant_residues'],
        'recipe_sha256': hashlib.sha256(recipes_path.read_bytes()).hexdigest(),
        'verified_native_inputs': [records[path] for path in sorted(used)],
        'elapsed_seconds': time.monotonic() - started,
    }
    (here / 'j24_protected_span_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps({k: v for k, v in receipt.items() if k not in ('factor_checks', 'verified_native_inputs', 'exact_cartan_determinant')}, indent=2))


if __name__ == '__main__':
    main()
