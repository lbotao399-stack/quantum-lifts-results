"""Full native Ward kernel: compact modular elimination and exact certificate.
The modular calculation is only a rank lower bound and candidate generator.
A full independent-coordinate rational kernel annihilating EVERY original
row is the matching upper bound. No modular-only membership claim.
"""
from array import array
from fractions import Fraction as F
import gzip,json,random,subprocess,sys,tempfile
from pathlib import Path
from flint import fmpq as Q
from ward_kernel_reconstruct import reconstruct

PRIMES=(998244353,999999937,1000037,1000033)
def compile_kernel(exe):
    subprocess.run(['g++','-O3','-std=c++17',str(Path(__file__).with_name('ward_incidence_kernel.cpp')),'-o',str(exe)],check=True)

def modular(rows,N,target,p,exe,folder):
    inp=folder/'rows.txt';out=folder/'kernel.txt'
    with inp.open('w') as f:
        f.write(f'{len(rows)} {N} {target} {p}\n')
        for row in rows:
            z=[]
            for j,v in sorted(row.items()):
                x=F(str(v))
                if x.denominator%p==0:return None
                w=x.numerator*pow(x.denominator,-1,p)%p
                if w:z.append((j,w))
            f.write(str(len(z))+' '+' '.join(f'{j} {v}' for j,v in z)+'\n')
    with inp.open() as f,out.open('w') as g:
        subprocess.run([str(exe)],stdin=f,stdout=g,check=True)
    inp.unlink()
    with out.open() as f:
        rank,processed,updates=map(int,next(f).split())
        print('COMPACT_WARD_MOD',p,rank,processed,updates,flush=True)
        assert processed==len(rows)
        if rank!=target:return None
        free=list(map(int,next(f).split()));s=N-target
        assert len(free)==s and free==sorted(set(free))
        V=[array('I',map(int,l.split())) for l in f]
        assert len(V)==N and all(len(v)==s and all(x<p for x in v) for v in V)
        assert all(list(V[j])==[int(k==i) for k in range(s)] for i,j in enumerate(free))
    out.unlink()
    return free,V

def rational_candidate(combined,modulus,free,rows):
    V=[]
    for rr in combined:
        v={}
        for i,x in enumerate(rr):
            q=reconstruct(x,modulus)
            if q is None:return None
            if q:v[i]=q
        V.append(v)
    assert all(V[j]=={i:Q(1)} for i,j in enumerate(free))
    for row in rows:
        z={}
        for j,x in row.items():
            a=Q(str(x))
            for k,y in V[j].items():
                c=z.get(k,0)+a*y
                if c:z[k]=c
                elif k in z:del z[k]
        if z:return None
    return V

def solve(rows,N,target,exe,folder,primes=PRIMES):
    combined=None;modulus=1;free=None
    for p in primes:
        trial=modular(rows,N,target,p,exe,folder)
        if trial is None:continue
        f,Z=trial
        if free is None:
            free=f;combined=Z;modulus=p
        elif f!=free:
            print('DIFFERENT_FREE_COORDINATES',p,flush=True)
            continue
        else:
            inv=pow(modulus,-1,p);new=modulus*p
            for i,(a,b) in enumerate(zip(combined,Z,strict=True)):
                z=(x+modulus*((y-x)*inv%p) for x,y in zip(a,b,strict=True))
                combined[i]=array('Q',z) if new<=2**64 else list(z)
            modulus=new
        del Z,trial
        V=rational_candidate(combined,modulus,free,rows)
        if V is not None:
            print('EXACT_FULL_KERNEL',N,target,len(free),len(rows)*len(free),modulus,flush=True)
            return free,V,modulus
        print('EXACT_RECONSTRUCTION_REJECTED',p,modulus,flush=True)
    raise ValueError('no certified full rational kernel; no affine membership claim')

def prepare(receipt,cache):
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
    target=rec['ward_rank']
    with tempfile.TemporaryDirectory() as d:
        folder=Path(d);exe=folder/'ward';compile_kernel(exe)
        free,V,modulus=solve(rows,N,target,exe,folder)
    # A complete exact parametrization: pivot x_j = sum V[j,k] x_free[k].
    # The existing consumer checks the digest, full rank and dependencies.
    free_set=set(free);digest=w.digest(rows)
    with gzip.open(cache,'wt') as f:
        f.write(json.dumps({'rows':len(rows),'rows_sha256':digest,'rank':target})+'\n')
        for j,v in enumerate(V):
            if j in free_set:continue
            entries=[[j,'1']]+[[free[k],str(-x)] for k,x in sorted(v.items())]
            f.write(json.dumps([j,entries],separators=(',',':'))+'\n')
    print('SCALAR_WARD_COMPLETE',N,len(rows),len(free),len(rows)*len(free),digest,modulus,flush=True)

def control():
    # Separate exact Fraction natural-index rank, plus every modular row
    # residual at two primes. These are generic, not production certificates.
    rng=random.Random(20261218);checks=rankchecks=0
    with tempfile.TemporaryDirectory() as d:
        folder=Path(d);exe=folder/'ward';compile_kernel(exe)
        for n in range(2,32):
            for _ in range(12):
                rows=[]
                for i in range(rng.randrange(0,n+4)):
                    rows.append({j:x for j in rng.sample(range(n),rng.randrange(1,min(n,7)+1)) if (x:=rng.randrange(-7,8))})
                piv={}
                for row in rows:
                    z={j:F(v) for j,v in row.items()}
                    while z:
                        k=min(z);u=z[k]
                        if k not in piv:piv[k]={j:v/u for j,v in z.items()};break
                        for j,v in piv[k].items():
                            x=z.get(j,0)-u*v
                            if x:z[j]=x
                            else:z.pop(j,None)
                for p in (1000037,998244353):
                    f,W=modular(rows,n,len(piv),p,exe,folder)
                    rankchecks+=1
                    for z in rows:
                        for k in range(len(f)):
                            assert sum(v*W[j][k] for j,v in z.items())%p==0;checks+=1
        assert (rankchecks,checks)==(720,35120)
        # Explicit rational cases exercise one- and multi-prime reconstruction.
        for denominator in (11,10000019):
            rows=[{0:denominator,1:1234567,2:3},{1:1,2:7}]
            f,V,m=solve(rows,3,2,exe,folder)
            assert len(f)==1 and len(V)==3
            assert V[f[0]]=={0:Q(1)}
    print('COMPACT_WARD_CONTROL',rankchecks,checks,flush=True)

if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='control':control()
    else:
        assert len(sys.argv)==3
        prepare(Path(sys.argv[1]),Path(sys.argv[2]))
