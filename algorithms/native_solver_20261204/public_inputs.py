"""Materialize explicitly pinned PUBLIC CODE, excluding all archived answers.

The historical review archive contains both definitions and results.  Only
source-code suffixes are extracted, before any algorithm starts; JSON, gzip,
pickle, candidates, frame arrays and recorded ranks are never installed.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import subprocess
import tarfile

ROOT = Path(__file__).resolve().parents[2]
REVIEW_PIN = '86df739ba22568d24f3cb20088a925bb1f1ef642'
ARCHIVE_PATH = 'reviews/so11-three-loop-audit-20261203/inputs/pinned_sources.tar.gz'
ARCHIVE_SHA256 = '557a948b4431b209e63548f4def94d581fa373c9fc03f7eb3616cda092d9913f'
FACTOR_PIN = 'a90728a6ca04d74f5475adae4bf37c8d94f34ac0'
FACTOR_ROOT = 'algorithms/dual_singlets_20261118/taylor_hooks'
FACTOR_FILES = ['unitary_parity.cpp','native/engine.cpp','native/levels.h','native/q1.h',
                'native/trace.h','native/batch.h','native/linalg.h','native/d1.h','native/core.h']
CODE_SUFFIXES = {'.py','.cpp','.hpp','.h'}


def git_bytes(pin, path):
    assert not any(x in path.lower() for x in ('highly_innovative','private'))
    return subprocess.check_output(['git','show',f'{pin}:{path}'],cwd=ROOT)


def prepare(destination):
    destination = Path(destination).resolve()
    destination.mkdir(parents=True,exist_ok=True)
    assert not any(destination.iterdir()), 'Input destination must be empty.'
    raw = git_bytes(REVIEW_PIN,ARCHIVE_PATH)
    assert hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA256
    manifest = []
    with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as archive:
        for member in archive.getmembers():
            path = PurePosixPath(member.name)
            assert not path.is_absolute() and '..' not in path.parts
            assert not any(x in member.name.lower() for x in ('highly_innovative','private'))
            if not member.isfile() or path.suffix not in CODE_SUFFIXES:
                continue
            assert path.parts[0] == 'sources'
            relative = Path(*path.parts[1:])
            data = archive.extractfile(member).read()
            target = destination/relative
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(data)
            manifest.append(dict(path=str(relative),sha256=hashlib.sha256(data).hexdigest(),
                                 origin_commit=REVIEW_PIN,origin_archive=ARCHIVE_PATH))
    for name in FACTOR_FILES:
        path = f'{FACTOR_ROOT}/{name}'
        data = git_bytes(FACTOR_PIN,path)
        target = destination/path
        target.parent.mkdir(parents=True,exist_ok=True)
        target.write_bytes(data)
        manifest.append(dict(path=path,sha256=hashlib.sha256(data).hexdigest(),origin_commit=FACTOR_PIN))
    assert all(p.suffix in CODE_SUFFIXES for p in destination.rglob('*') if p.is_file())
    result = dict(public_code_only=True,archived_answers_installed=False,
                  source_archive_sha256=ARCHIVE_SHA256,files=sorted(manifest,key=lambda e:e['path']))
    return result


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination',type=Path)
    parser.add_argument('--manifest',type=Path,required=True)
    args=parser.parse_args()
    result=prepare(args.destination)
    args.manifest.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(public_code_only=True,files=len(result['files']),destination=str(args.destination))))
