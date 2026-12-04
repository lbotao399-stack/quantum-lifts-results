#!/usr/bin/env python3
"""Authenticate and restore the published exact construction/verification data."""
from hashlib import sha256
import json
from pathlib import Path, PurePosixPath
import tarfile

HERE = Path(__file__).resolve().parent
FROZEN = HERE.parent / 'structural_reduction_20261204'
ARCHIVES = {
    'uniform-construction-grid.tar.gz': '5b1cdc29bd5d4f69dd28618f770cd855a93cd9927b47cf04010af09a998bd351',
    'p6-complete.tar.gz': 'd4097e49f2f2ef723288bafb26fdf25c8beed9df9887595b1466efd96d574ea0',
    'p9-complete.tar.gz': '5d750944c950120fee05add161ba9d53a318193925fdd0442cc9b06907d7b93f',
    'p10-complete.tar.gz': '8a9b9cda1a2d75da04538140f862f7e16c5fcf15d566ce961b9a035c6f2aad8e',
}


def main():
    checked = 0
    for filename, expected_hash in ARCHIVES.items():
        path = FROZEN / 'certificates' / filename
        assert sha256(path.read_bytes()).hexdigest() == expected_hash, filename
        with tarfile.open(path, 'r:gz') as archive:
            manifest_member = next(m for m in archive.getmembers()
                                   if m.name.endswith('MANIFEST.json'))
            manifest = json.load(archive.extractfile(manifest_member))
            for member in archive.getmembers():
                if member == manifest_member:
                    continue
                assert member.isfile()
                parts = PurePosixPath(member.name).parts
                assert len(parts) == 2 and parts[0].startswith('p')
                power = int(parts[0][1:])
                assert power in range(6, 14) and parts[1] not in ('.', '..')
                data = archive.extractfile(member).read()
                metadata = manifest['files'].get(member.name, manifest['files'].get(parts[1]))
                assert metadata is not None
                assert sha256(data).hexdigest() == metadata['sha256']
                assert len(data) == metadata['bytes']
                suffix = 'final' if power in (6, 9, 10) else 'uniform'
                destination = FROZEN / 'work' / f'p{power}-{suffix}-20261204' / parts[1]
                destination.parent.mkdir(parents=True, exist_ok=True)
                if destination.exists():
                    assert destination.read_bytes() == data, destination
                else:
                    destination.write_bytes(data)
                checked += 1
    print(json.dumps({'status': 'passed', 'authenticated_archives': len(ARCHIVES),
                      'authenticated_file_records': checked,
                      'scope': 'Restores exact published data; this is not fresh scientific generation.'}))


if __name__ == '__main__':
    main()
