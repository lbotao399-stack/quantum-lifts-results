"""Complete native Ward kernel, chart-compatible disk CRT and exact residuals.

Changing the basis of a complete modular kernel by an invertible square
matrix preserves the entire kernel. No native cochain projection is used.
Each accepted prime is independently saved; no rank-only result is accepted.
"""
from array import array
from contextlib import ExitStack
from fractions import Fraction as F
from hashlib import sha256
import gzip,json,sys
from pathlib import Path
from flint import fmpq as Q,nmod_mat
from prepare_modular_scalar import compile_kernel,modular
from ward_kernel_reconstruct import reconstruct

PRIMES=(998244353,999999937,999999929,999999893,999999883,999999797,
        999999761,999999757)
CHUNK=1024

def hash_file(path):
    h=sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()

def write_chart(path,Z,free,old_free,p):
    # Z has every native row. Normalize in an invertible coordinate chart.
    s=len(free); assert len(old_free)==s
    assert all(list(Z[j])==[int(k==i) for k in range(s)] for i,j in enumerate(old_free))
    B=None
    if free!=old_free and s:
        A=nmod_mat([list(Z[j]) for j in free],p)
        if A.rank()!=s:return False
        B=A.inv()
    tmp=path.with_suffix('.partial')
    with tmp.open('wb') as f:
        for i in range(0,len(Z),CHUNK):
            rows=Z[i:i+CHUNK]
            if B is None:
                for row in rows:array('I',row).tofile(f)
            else:
                U=nmod_mat([list(row) for row in rows],p)*B
                for j in range(len(rows)):
                    array('I',(int(U[j,k]) for k in range(s))).tofile(f)
        assert array('I').itemsize==4
    with tmp.open('rb') as f:
        for i,j in enumerate(free):
            f.seek(4*s*j);v=array('I');v.fromfile(f,s)
            assert list(v)==[int(k==i) for k in range(s)]
    tmp.replace(path)
    return True

def exact_candidate(folder,meta,rows):
    N=meta['N'];free=meta['free'];s=len(free)
    primes=[e['p'] for e in meta['accepted']]
    M=1
    for p in primes:M*=p
    weights=[(M//p)*pow(M//p,-1,p) for p in primes]
    V=[]
    with ExitStack() as stack:
        files=[stack.enter_context((folder/e['file']).open('rb')) for e in meta['accepted']]
        for j in range(N):
            blocks=[]
            for f in files:
                a=array('I');a.fromfile(f,s);blocks.append(a)
            v={}
            for k in range(s):
                x=sum(a[k]*w for a,w in zip(blocks,weights,strict=True))%M
                q=reconstruct(x,M)
                if q is None:return None,M
                if q:v[k]=q
            V.append(v)
        assert all(not f.read(1) for f in files)
    assert all(V[j]=={i:Q(1)} for i,j in enumerate(free))
    # Upper rank bound: a full independent rational kernel annihilates every row.
    for row in rows:
        z={}
        for j,x in row.items():
            a=Q(str(x))
            for k,y in V[j].items():
                c=z.get(k,0)+a*y
                if c:z[k]=c
                elif k in z:del z[k]
        if z:return None,M
    return V,M

def save_manifest(folder,meta):
    p=folder/'manifest.json';q=p.with_suffix('.partial')
    q.write_text(json.dumps(meta,indent=2)+'\n');q.replace(p)

def solve(rows,N,target,digest,folder):
    folder.mkdir(parents=True,exist_ok=True)
    manifest=folder/'manifest.json'
    if manifest.exists():
        meta=json.loads(manifest.read_text())
        assert (meta['N'],meta['rank'],meta['rows'],meta['digest'],meta['byteorder'])==(N,target,len(rows),digest,sys.byteorder)
        assert len(meta['free'])==N-target and meta['free']==sorted(set(meta['free']))
        assert len({e['p'] for e in meta['accepted']})==len(meta['accepted'])
        for e in meta['accepted']:
            assert e['p'] in PRIMES and e['file']==f"kernel-{e['p']}.bin"
            f=folder/e['file'];assert f.stat().st_size==4*N*(N-target) and hash_file(f)==e['sha256']
        V,M=exact_candidate(folder,meta,rows)
        if V is not None:return meta['free'],V,M
    else:
        meta=dict(N=N,rank=target,rows=len(rows),digest=digest,byteorder=sys.byteorder,
                  free=None,accepted=[])
    exe=folder/'ward';compile_kernel(exe)
    try:
        for p in PRIMES:
            if p in {e['p'] for e in meta['accepted']}:continue
            trial=modular(rows,N,target,p,exe,folder)
            if trial is None:continue
            old_free,Z=trial
            if meta['free'] is None:meta['free']=old_free
            path=folder/f'kernel-{p}.bin'
            ok=write_chart(path,Z,meta['free'],old_free,p)
            del Z,trial
            if not ok:
                print('SINGULAR_COMMON_CHART',p,flush=True);continue
            assert path.stat().st_size==4*N*(N-target)
            meta['accepted'].append(dict(p=p,file=path.name,sha256=hash_file(path),original_free=old_free))
            save_manifest(folder,meta)
            print('COMMON_CHART_SAVED',p,N,target,N-target,len(meta['accepted']),flush=True)
            V,M=exact_candidate(folder,meta,rows)
            if V is not None:
                print('EXACT_FULL_KERNEL',N,target,N-target,len(rows)*(N-target),M,flush=True)
                return meta['free'],V,M
            print('EXACT_RECONSTRUCTION_REJECTED',p,M,flush=True)
    finally:
        exe.unlink(missing_ok=True)
    raise ValueError('no certified full rational kernel; preserve saved modular checkpoints')

def prepare(receipt,cache,folder):
    assert __debug__
    import bounded_scalar_affine as bounded
    import standard_monomials as sm
    bounded.bound(expansion=256,straighten=2048,det=1024)
    import scalar_incidence_affine as scalar
    import ward_sparse_native as w
    rec=json.loads(receipt.read_text());assert rec['status']=='actual_rhs_assembled'
    rows,N=scalar.native_rows(rec)
    for name,cap in [('expansion',256),('straighten',2048),('det',1024)]:
        f=getattr(sm,name);assert f.cache_info().maxsize==cap;f.cache_clear()
    target=rec['ward_rank'];digest=w.digest(rows)
    free,V,M=solve(rows,N,target,digest,folder)
    free_set=set(free)
    with gzip.open(cache,'wt') as f:
        f.write(json.dumps({'rows':len(rows),'rows_sha256':digest,'rank':target})+'\n')
        for j,v in enumerate(V):
            if j not in free_set:
                entries=[[j,'1']]+[[free[k],str(-x)] for k,x in sorted(v.items())]
                f.write(json.dumps([j,entries],separators=(',',':'))+'\n')
    print('SCALAR_WARD_COMPLETE',N,len(rows),len(free),len(rows)*len(free),digest,M,flush=True)

def control():
    # Independent rational prescription, different identity chart at every
    # other prime, nontrivial denominators requiring a multiprime modulus.
    from tempfile import TemporaryDirectory
    from random import Random
    rng=Random(20261218)
    nchecks=0
    with TemporaryDirectory() as d:
        folder=Path(d)
        for rep in range(16):
            W=[[F(1),F(0)],[F(0),F(1)],
               [F(1234567+rep,1000033),F(-765431,1000037)],
               [F(1),F(2+rep)],[F(0),F(1)]]
            W.extend([[F(rng.randrange(-1000000,1000001),1000033),
                       F(rng.randrange(-1000000,1000001),1000037)] for _ in range(4)])
            rows=[{i:F(1),0:-a,1:-b} for i,(a,b) in enumerate(W) if i>=2]
            meta=dict(N=len(W),rank=len(W)-2,free=[0,1],accepted=[])
            for k,p in enumerate((1009,1013,1019,1021,1031)):
                # Alternate chart independently from the producer's matrix inversion.
                U=W if k%2==0 else [[a,b-(2+rep)*a] for a,b in W]
                old=[0,1] if k%2==0 else [3,4]
                Z=[array('I',(v.numerator*pow(v.denominator,-1,p)%p for v in row)) for row in U]
                path=folder/f'kernel-{p}.bin'
                assert write_chart(path,Z,[0,1],old,p)
                with path.open('rb') as f:
                    for row in W:
                        v=array('I');v.fromfile(f,2)
                        assert list(v)==[x.numerator*pow(x.denominator,-1,p)%p for x in row];nchecks+=2
                meta['accepted'].append(dict(p=p,file=path.name,sha256=hash_file(path)))
            V,M=exact_candidate(folder,meta,rows)
            assert V is not None and M==1009*1013*1019*1021*1031
            assert all([V[j].get(k,Q(0)) for k in range(2)]==[Q(str(x)) for x in row] for j,row in enumerate(W))
            # Reject an inconsistent original equation even if CRT reconstructs.
            assert exact_candidate(folder,meta,rows+[{0:F(1)}])[0] is None
    print('COMMON_CHART_CRT_CONTROL',nchecks,16,flush=True)

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='control':control()
    else:
        assert len(sys.argv)==4
        prepare(*map(Path,sys.argv[1:]))
