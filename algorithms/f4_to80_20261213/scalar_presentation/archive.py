"""Archive and authenticate every completed exterior-cube and S222 input/output."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent


def pack(frame,work,output):
    output.mkdir(parents=True,exist_ok=True)
    exact=json.loads((work/'scalar-kernels.json').read_text())
    assert exact['all_reconstructions_succeeded']
    assert 'exact_columns 202' in (work/'scalar-exact.stderr').read_text()
    review=json.loads((frame/'review.json').read_text());assert review['passed']
    groups={'frame':{f'frame/{name}':frame/name for name in ['cube-frame.json','review.json']}}
    names=['colour.dat','cube-frame.dat','scalar-types.dat','scalar-preparation.json',
           'scalar-kernels.json','scalar-exact.dat','scalar-exact.log','scalar-exact.stderr','scalar-exact-resource.json']
    groups['exact']={f'scalar/{name}':work/name for name in names}
    for prime in exact['primes']:
        names=[str(path.relative_to(work)) for path in sorted((work/f'seed{prime}').glob('*.txt'))]
        assert len(names)==53
        names += [f'scalar{prime}.log',f'scalar{prime}.stderr',f'resource{prime}.json']
        groups[f'prime{prime}']={f'scalar/{name}':work/name for name in names}
    manifest={'archives':{},'files':{},'score_claim':0}
    for label,paths in groups.items():
        content={}
        for name,path in paths.items():
            raw=path.read_bytes();manifest['files'][name]=sha256(raw).hexdigest();content[name]=raw.decode()
        raw=gzip.compress(json.dumps(content,sort_keys=True,separators=(',',':')).encode(),mtime=0)
        filename=label+'.json.gz';(output/filename).write_bytes(raw)
        manifest['archives'][filename]={'sha256':sha256(raw).hexdigest(),'bytes':len(raw),'files':len(paths)}
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'files':len(manifest['files']),'archives':len(groups),'bytes':sum(row['bytes'] for row in manifest['archives'].values())}))


def restore(archives,output):
    manifest=json.loads((archives/'manifest.json').read_text());seen=set()
    for name,receipt in manifest['archives'].items():
        raw=(archives/name).read_bytes();assert len(raw)==receipt['bytes'] and sha256(raw).hexdigest()==receipt['sha256']
        content=json.loads(gzip.decompress(raw));assert len(content)==receipt['files']
        for filename,text in content.items():
            relative=Path(filename);assert not relative.is_absolute() and '..' not in relative.parts and filename not in seen
            raw=text.encode();assert sha256(raw).hexdigest()==manifest['files'][filename]
            target=output/relative;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw);seen.add(filename)
    assert seen==set(manifest['files'])
    return manifest


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--frame',type=Path);parser.add_argument('--work',type=Path)
    parser.add_argument('--archives',type=Path,default=HERE/'data')
    parser.add_argument('--output',type=Path);parser.add_argument('--restore',action='store_true')
    args=parser.parse_args()
    if args.restore:
        assert args.output is not None
        result=restore(args.archives,args.output);print(json.dumps({'restored_files':len(result['files'])}))
    else:
        assert args.frame and args.work
        pack(args.frame,args.work,args.archives)
