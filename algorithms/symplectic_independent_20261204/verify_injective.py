#!/usr/bin/env python3
"""Independently check injectivity of Q on a complete finite identity bank."""
import argparse
import json
from pathlib import Path
import time

from verify import act, decode_row, load
from verify_quotient import differential, inventory, modular_rank, sha


def run(source, output):
    started = time.monotonic()
    data = load(source)
    weight, length = tuple(data['weight']), data['length']
    rows = [decode_row(row) for row in data['relations']]
    images = [differential(row) for row in rows]
    assert len(rows) == data['formal_dimension'] - data['native_dimension']
    for image in images:
        assert not act(image, True)
        assert all(inventory(word) == (length + 1, weight) for word in image)
        assert not differential(image)
    image_rank, _ = modular_rank(images)
    assert image_rank == len(rows)
    result = {
        'passed': True, 'source': str(source), 'source_sha256': sha(source),
        'verifier_sha256': sha(Path(__file__)),
        'support_sha256': {name: sha(Path(__file__).with_name(name)) for name in (
            'verify.py', 'characters.py', 'verify_quotient.py')},
        'rank': data['rank'], 'weight': weight, 'source_length': length,
        'complete_source_identity_dimension': len(rows),
        'independent_image_rank_mod_1000003': image_rank,
        'exact_image_rank_over_Q': image_rank,
        'all_literal_squared_differentials_zero': True,
        'injective_over_Q': True,
        'scope': 'Rank lower bound equals source dimension; complete source identities are certified in the separate relation receipt.',
        'wall_seconds': round(time.monotonic() - started, 6)}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        parser.error('Assertions must remain enabled')
    run(args.source, args.out)
