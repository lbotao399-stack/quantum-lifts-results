#!/usr/bin/env python3
"""Preserve the exact stopped search recipes without a large pickle payload.

This reads only the explicitly authenticated checkpoint produced in this
experiment. It does not independently certify the reported partial rank.
"""
import gzip
import hashlib
import json
from pathlib import Path
import pickle

HERE = Path(__file__).resolve().parent
EXPECTED = 'ef7fec455dcd2e02913a05ef7438f6dd2da942539ee8c98a19ad5eb17f84e6ee'


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    path = HERE / 'work/pfaffian-identities-Y11-checkpoint.pkl.gz'
    raw = path.read_bytes()
    assert digest(raw) == EXPECTED
    state = pickle.loads(gzip.decompress(raw))
    blocks = []
    for index, block in sorted(state['blocks'].items()):
        assert len(block['recipes']) == len(block['rows'])
        item = {key: value for key, value in block.items() if key != 'rows'}
        item['id'] = index
        item['retained_rows'] = len(block['rows'])
        item['native_rows'] = []
        for row in block['rows']:
            coefficients = [[coefficient, word] for word, coefficient in sorted(row.items())]
            encoded = json.dumps(coefficients, separators=(',', ':')).encode()
            item['native_rows'].append({'terms': len(row), 'sha256': digest(encoded)})
        blocks.append(item)
    assert sum(item['retained_rows'] for item in blocks) == 123
    output = {
        'schema': 'stopped-Sp4-I11-search-recipe-checkpoint-v1',
        'complete': False, 'required_dimension': 132,
        'reported_retained_rows': 123,
        'checkpoint_sha256': EXPECTED,
        'checkpoint_bytes': len(raw),
        'exporter_sha256': digest(Path(__file__).read_bytes()),
        'metadata': {key: value for key, value in state.items() if key != 'blocks'},
        'blocks': blocks,
        'row_digest_encoding': 'JSON of [coefficient, native-word] pairs in sorted native-word order, separators comma and colon, UTF-8.',
        'scope': 'Exact recipe and search-state preservation only. The123 retained rows do not form a complete132-dimensional basis; their image rank was never evaluated in this experiment.',
        'superseded_by': 'Public independent rank116 image witness f117083b149e5e24d629a4ec91c788bb70f0fdf6; complete source saturation is unnecessary for the116+195 proof.',
        'score_points': 0,
    }
    target = HERE / 'retained-recipes.json'
    target.write_text(json.dumps(output, sort_keys=True, separators=(',', ':')) + '\n')
    print(json.dumps({'retained_rows': 123, 'bytes': target.stat().st_size,
                      'sha256': digest(target.read_bytes())}))


if __name__ == '__main__':
    main()
