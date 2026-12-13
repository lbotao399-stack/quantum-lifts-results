"""Package or restore the complete rational and modular calculation.

The archives contain every modular seed named in the rational certificate,
all native input tables, the exact verifier log and measured resources.
Binary executables and regenerable compiler output are not archived.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def digest(data):
    return sha256(data).hexdigest()


def pack(work, output):
    output.mkdir(parents=True, exist_ok=True)
    exact = json.loads((work / 'exact-kernels.json').read_text())
    assert exact['all_rational_reconstructions_succeeded']
    groups = {'exact': [name for name in (
        'colour.dat', 'types.dat', 'preparation.json', 'exact-kernels.json',
        'exact-seeds.txt', 'exact-verification.log', 'exact-verification.stderr',
        'exact-resource.json')]}
    for prime in exact['primes']:
        groups['prime' + str(prime)] = [
            str(path.relative_to(work)) for path in sorted((work / ('seed' + str(prime))).glob('*.txt'))
        ] + ['mod' + str(prime) + '.txt', 'mod' + str(prime) + '.stderr',
             'resource' + str(prime) + '.json']
    manifest = {'archives': {}, 'files': {}, 'score_claim': 0,
                'exact_paired_kernel_dimension': 30112,
                'exact_certificate_sha256': digest((work / 'exact-kernels.json').read_bytes()),
                'original_input_preparation_retained': True}
    for name, paths in groups.items():
        content = {}
        for path in paths:
            raw = (work / path).read_bytes()
            content[path] = raw.decode('utf-8')
            manifest['files'][path] = digest(raw)
        payload = gzip.compress(json.dumps(content, sort_keys=True, separators=(',', ':')).encode(), mtime=0)
        filename = name + '.json.gz'
        (output / filename).write_bytes(payload)
        manifest['archives'][filename] = {'sha256': digest(payload), 'bytes': len(payload),
                                          'files': len(paths)}
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({'archives': len(groups), 'files': len(manifest['files']),
                      'compressed_bytes': sum(x['bytes'] for x in manifest['archives'].values())}))


def restore(source, output):
    manifest = json.loads((source / 'manifest.json').read_text())
    output.mkdir(parents=True, exist_ok=True)
    seen = set()
    for filename, info in manifest['archives'].items():
        raw = (source / filename).read_bytes()
        assert len(raw) == info['bytes'] and digest(raw) == info['sha256']
        files = json.loads(gzip.decompress(raw))
        assert len(files) == info['files']
        for path, text in files.items():
            relative = Path(path)
            assert not relative.is_absolute() and '..' not in relative.parts and path not in seen
            payload = text.encode()
            assert digest(payload) == manifest['files'][path]
            target = output / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(payload)
            seen.add(path)
    assert seen == set(manifest['files'])
    print(json.dumps({'restored_files': len(seen), 'exact_certificate_sha256':
                      digest((output / 'exact-kernels.json').read_bytes())}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument('--pack', type=Path)
    action.add_argument('--restore', action='store_true')
    parser.add_argument('--archives', type=Path, default=HERE / 'data')
    parser.add_argument('--output', type=Path)
    arguments = parser.parse_args()
    if arguments.pack:
        pack(arguments.pack, arguments.archives)
    else:
        assert arguments.output is not None
        restore(arguments.archives, arguments.output)
