#!/usr/bin/env python3
"""Recover and authenticate the already public incoming-channel checkpoints."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / 'algorithms/sp4_incoming_20261204'


def main(destination):
    manifest = json.loads((SOURCE / 'FROZEN_INPUTS_ARCHIVE.json').read_text())
    parts = []
    for part in manifest['parts']:
        raw = (SOURCE / part['path']).read_bytes()
        assert len(raw) == part['bytes']
        assert hashlib.sha256(raw).hexdigest() == part['sha256']
        parts.append(raw)
    archive = b''.join(parts)
    assert len(archive) == manifest['bytes']
    assert hashlib.sha256(archive).hexdigest() == manifest['sha256']
    destination.mkdir(parents=True, exist_ok=True)
    expected = {item['path']: item for item in manifest['members']}
    extracted = []
    with tarfile.open(fileobj=io.BytesIO(archive), mode='r:gz') as stream:
        for member in stream.getmembers():
            assert member.isfile() and member.name in expected
            assert len(Path(member.name).parts) == 1
            item = expected[member.name]
            raw = stream.extractfile(member).read()
            assert len(raw) == item['bytes']
            assert hashlib.sha256(raw).hexdigest() == item['sha256']
            target = destination / member.name
            if target.exists():
                assert target.read_bytes() == raw, member.name
            else:
                target.write_bytes(raw)
            extracted.append(member.name)
    assert len(extracted) == len(set(extracted)) == len(expected)
    print(json.dumps({'passed': True, 'archive_sha256': manifest['sha256'],
                      'authenticated_members': len(extracted)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE / 'work')
    main(parser.parse_args().out)
