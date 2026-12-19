"""Read-only independent rational audit of the six named Actions archives.
Usage: python -B review_1014_additive_archives.py DIRECTORY
DIRECTORY contains github-actions-artifact-<id>.zip for every pinned artifact.
No native rank, full Casimir recomputation, or page decision is claimed.
"""
from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
import hashlib,zipfile,json,sys
from pathlib import Path
sys.set_int_max_str_digits(0)
sha=lambda x:hashlib.sha256(x).hexdigest()
labels='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
roots=[tuple(a if j==i else 0 for j in range(4)) for i in range(4) for a in [-2,2]]+[tuple(a if k==i else b if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for a,b in product([-2,2],repeat=2)]+list(product([-1,1],repeat=4))
assert len(set(roots))==48
W=roots+[(0,)*4]*4
def eu(s):
    a,b,c,d=map(int,s)
    return (2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c)
C=Counter(tuple(x+y for x,y in zip(a,b)) for a,b in product(W,repeat=2))
assert sum(C.values())==2704
T={s:C[tuple(x-y for x,y in zip(eu(s),eu('1014')))] for s in labels}
D=Counter(W)
assert T=={s:sum(m*D[tuple(x-y-z for x,y,z in zip(eu(s),eu('1014'),w))] for w,m in D.items()) for s in labels}
pins={
17176159689:'93f6dfd0a5bff6c6df13610bd63fed4fc2fb21a4cfd32ff7d5c758473a7307ab',
17178435912:'39de4f6b9a5bc72c4a3505a46a623ec56825a3bc79c9fd244ce8f208347154cb',
17191659585:'2384bcb1fd192550724a8958c399806690fdc3a11d8ab0f6b51f6e8ff718aa8c',
17197963652:'355d4ab801e560c3c1750ffb16827657c32b864747ff980886922d5cc66b8b7e',
17194201847:'92977224b221e0f43be8ce16b611bfff71df183bc08de9b72643a920f1317905',
17197199629:'4592e4acde3ae368ec2047a480144399bc8c1704322275b71f0aa039cfd605d5'}
def archive(id):
    path=Path(sys.argv[1])/f'github-actions-artifact-{id}.zip'
    assert sha(path.read_bytes())==pins[id]
    return zipfile.ZipFile(path)
def parse(raw,label,n):
    a=raw.decode().splitlines()
    if label is not None:assert a.pop(0)==f'{label} {n}'
    assert len(a)==n
    v=[list(map(F,l.split())) for l in a]
    assert all(len(r)==5 for r in v)
    return v
def stats(raw,v):
    return dict(sha256=sha(raw),nonzero=sum(bool(x) for r in v for x in r),
                max_denominator_bits=max(x.denominator.bit_length() for r in v for x in r))
out=dict(terminal_pairs=T,remaining_zero=[s for s in labels[13:] if not T[s]],
         remaining_supported=[s for s in labels[13:] if T[s]],archives={},shards={})
query_hashes=set()
for id in list(pins)[:3]:
    with archive(id) as z:
        p='factor-checkpoints/'
        raw=z.read(p+'input.txt')
        assert sha(raw)==z.read(p+'input.sha256').decode().strip()
        lines=raw.decode().splitlines();n=int(lines[0])
        assert Counter(l.split()[0] for l in lines[n+1:])=={'F':5295,'M':187}
        query_hashes.add(sha('\n'.join(lines[n+1:]).encode()))
        log=z.read(p+'stderr.txt').decode()
        assert {l.split()[1] for l in log.splitlines() if l.startswith('BLOCK_COMPLETE ')}==set(labels[:13])
        rec=dict(archive_sha256=pins[id],input_sha256=sha(raw),tensor_terms=n,blocks={})
        for s in labels[:13]:
            b=z.read(p+'block-'+s+'.txt');v=parse(b,s,5482)
            r=stats(b,v);assert T[s] or not r['nonzero'];rec['blocks'][s]=r
        out['archives'][id]=rec
assert query_hashes=={'5f4aecb8bafe8462719ddd90f3514bcd0ed990b56af9e5bf96a569caba937170'}
for id in list(pins)[3:]:
    with archive(id) as z:
        r=json.loads(z.read('shard.json'));s=r['group']
        assert r['input_sha256']=='2748d2972c42652c7793b5c3ceceeb1824cf6c84521eb939b690ea857b046367'
        assert r['active']==labels and r['selected']==[s] and r['exact_sum_checks']==16680
        raw=z.read('block-'+s+'.txt');assert sha(raw)==r['blocks'][s]
        v=parse(raw,s,3336);w=parse(z.read('stdout.txt'),None,3336)
        assert v==w
        out['shards'][id]=dict(label=s,archive_sha256=pins[id],**stats(raw,v))
out['1014_entries_inspected']=3*13*5482*5
out['0015_exact_block_sum_checks']=3*3336*5
out['score_credit']=0
print(json.dumps(out,indent=2))
