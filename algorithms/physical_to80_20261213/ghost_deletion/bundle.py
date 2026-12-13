"""Archive or restore every input, finite-field map, and rational equation check."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(raw):
    return sha256(raw).hexdigest()


def pack(work, output):
    output.mkdir(parents=True, exist_ok=True)
    targets = json.loads((work / 'target-kernels.json').read_text())
    maps = json.loads((work / 'map-candidate.json').read_text())
    assert targets['passed'] and maps['all_reconstructions_succeeded']
    assert (work / 'exact-map.log').read_text().splitlines()[-1] == 'PASSED 97 182 1434467'
    groups = {'exact': [str(p.relative_to(work)) for p in sorted(work.iterdir())
                        if p.is_file() and p.suffix in ('.dat', '.json', '.log', '.txt')]}
    for prime in targets['primes']:
        groups['target' + str(prime)] = [str(p.relative_to(work)) for p in
            sorted((work / ('target-seed' + str(prime))).glob('*.txt'))]
        assert len(groups['target' + str(prime)]) == 190
    for prime in maps['primes']:
        groups['map' + str(prime)] = [str(p.relative_to(work)) for p in
            sorted((work / ('map' + str(prime))).glob('*.txt'))]
        assert len(groups['map' + str(prime)]) == 97
    manifest = {'files': {}, 'archives': {}, 'score_claim': 0,
                'exact_source_types': 97, 'exact_source_columns': 182,
                'literal_rational_coefficient_equations': 1434467}
    for group, names in groups.items():
        content = {}
        for name in names:
            raw = (work / name).read_bytes()
            content[name] = raw.decode()
            manifest['files'][name] = digest(raw)
        payload = gzip.compress(json.dumps(content, sort_keys=True, separators=(',', ':')).encode(), mtime=0)
        name = group + '.json.gz'
        (output / name).write_bytes(payload)
        manifest['archives'][name] = {'sha256': digest(payload), 'bytes': len(payload), 'files': len(content)}
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({'archives': len(groups), 'files': len(manifest['files']),
                      'compressed_bytes': sum(v['bytes'] for v in manifest['archives'].values())}))


def restore(source, output):
    manifest = json.loads((source / 'manifest.json').read_text())
    output.mkdir(parents=True, exist_ok=True)
    seen = set()
    for name, record in manifest['archives'].items():
        raw = (source / name).read_bytes()
        assert digest(raw) == record['sha256'] and len(raw) == record['bytes']
        content = json.loads(gzip.decompress(raw))
        assert len(content) == record['files']
        for path, value in content.items():
            relative = Path(path)
            assert not relative.is_absolute() and '..' not in relative.parts and path not in seen
            raw = value.encode()
            assert digest(raw) == manifest['files'][path]
            target = output / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(raw)
            seen.add(path)
    assert seen == set(manifest['files'])
    print(json.dumps({'restored_files': len(seen), 'every_sha256_matched': True}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--pack', type=Path)
    group.add_argument('--restore', action='store_true')
    parser.add_argument('--archives', type=Path, default=HERE / 'data')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.pack:
        pack(args.pack, args.archives)
    else:
        assert args.output is not None
        restore(args.archives, args.output)
