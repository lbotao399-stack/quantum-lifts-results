"""Restore only the pinned public files listed in certificate_audit/source_manifest.json.

Choose --git-repository /path/to/quantum-lifts-results or --download.
Use --check-only to verify an already restored selective source tree.
No full historical checkout or unlisted source path is read.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import urllib.parse
import urllib.request

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--git-repository',type=Path)
    mode.add_argument('--download',action='store_true')
    mode.add_argument('--check-only',action='store_true')
    args=parser.parse_args()
    manifest=json.loads((HERE/'certificate_audit/source_manifest.json').read_text())
    assert manifest['repository']=='lbotao399-stack/quantum-lifts-results'
    assert manifest['source_commit']=='9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9'
    target=(HERE/'certificate_audit/repo').resolve()

    def restore(record):
        relative=Path(record['path'])
        if relative.is_absolute() or '..' in relative.parts or any(
                part in ('private','HIGHLY_INNOVATIVE') for part in relative.parts):
            raise ValueError('Disallowed source path')
        destination=(target/relative).resolve()
        if not destination.is_relative_to(target):
            raise ValueError('Source path escapes the selective tree')
        if args.check_only:
            raw=destination.read_bytes()
        elif args.git_repository:
            raw=subprocess.check_output(['git','show',manifest['source_commit']+':'+record['path']],
                                        cwd=args.git_repository)
        else:
            url='https://raw.githubusercontent.com/'+manifest['repository']+'/'+manifest['source_commit']+'/'
            url+=urllib.parse.quote(record['path'],safe='/')
            with urllib.request.urlopen(url,timeout=60) as response:
                raw=response.read()
        assert len(raw)==record['bytes'],relative
        assert hashlib.sha256(raw).hexdigest()==record['sha256'],relative
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==record['git_blob_sha1'],relative
        if not args.check_only:
            destination.parent.mkdir(parents=True,exist_ok=True)
            destination.write_bytes(raw)
        return len(raw)

    with ThreadPoolExecutor(max_workers=4) as pool:
        sizes=list(pool.map(restore,manifest['files']))
    print(json.dumps({'files_verified':len(sizes),'bytes_verified':sum(sizes),
                      'source_commit':manifest['source_commit'],'check_only':args.check_only},indent=2))


if __name__=='__main__':
    main()
