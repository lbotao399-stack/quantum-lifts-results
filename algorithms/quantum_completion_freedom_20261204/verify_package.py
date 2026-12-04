#!/usr/bin/env python3
"""Check the published package's byte counts and SHA-256 values."""
from pathlib import Path
import hashlib
import json


def main():
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / 'MANIFEST.json').read_text())
    total = 0
    for record in manifest['files']:
        path = root / record['path']
        assert path.resolve().is_relative_to(root), record['path']
        payload = path.read_bytes()
        assert len(payload) == record['bytes'], record['path']
        assert hashlib.sha256(payload).hexdigest() == record['sha256'], record['path']
        total += len(payload)
    print(json.dumps({'status': 'passed', 'files': len(manifest['files']), 'bytes': total,
                      'scope': 'Artifact integrity; mathematical replay commands are separate'}))


if __name__ == '__main__':
    main()
