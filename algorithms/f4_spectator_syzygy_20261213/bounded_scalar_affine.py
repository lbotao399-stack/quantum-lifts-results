"""Memory-bounded literal scalar affine solve and independent Ward rank.
All original polynomial comparisons and native rows remain mandatory.
Cache eviction only discards memoized values, never mathematical terms.
"""
import argparse,hashlib,json,subprocess,sys,tempfile
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from fractions import Fraction
from pathlib import Path
import standard_monomials as sm
sys.set_int_max_str_digits(0)

def bound(expansion=1024,straighten=8192,det=4096):
    for name,cap in [('expansion',expansion),('straighten',straighten),('det',det)]:
        f=getattr(sm,name)
        f.cache_clear()
        setattr(sm,name,lru_cache(maxsize=cap)(f.__wrapped__))

def control():
    def check():
        h=hashlib.sha256();n=terms=straightened=0
        for d in (2,3):
            for w in combinations_with_replacement(list(combinations(range(6),3)),d):
                lhs=sm.expansion(w);rhs={};st=sm.straighten(w)
                for k,v in st.items():
                    assert all(all(a<=b for a,b in zip(x,y)) for x,y in zip(k,k[1:]))
                    for m,t in sm.expansion(k).items():sm.add(rhs,m,v*t)
                assert lhs==rhs
                h.update(json.dumps([w,sorted(lhs.items()),sorted(st.items())],separators=(',',':')).encode())
                n+=1;terms+=len(lhs);straightened+=len(st)
        return n,terms,straightened,h.hexdigest()
    a=check();bound(32,64,16);b=check()
    assert a==b==(1750,257550,2616,'065c7bb1712b576cc29d55f4e28c9443159e5974a6823fafc19c87858c11a221')
    assert sm.expansion.cache_info().misses>32 and sm.straighten.cache_info().misses>64
    print('BOUNDED_POLYNOMIAL_CONTROL',a,sm.expansion.cache_info(),sm.straighten.cache_info(),flush=True)

def rank(receipt,output):
    import scalar_incidence_affine as s
    import ward_sparse_native as w
    rec=json.loads(receipt.read_text())
    rows,N=s.native_rows(rec)
    digest=w.digest(rows)
    assert N==63611 and len(rows)==147335 and rec['ward_rank']==63572
    assert digest=='6f04b48a03dc4a4206121b457ad657990e7112875a46c7b351480e378084d0a6'
    p=1000037
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'rank';inp=Path(tmp)/'rows.txt'
        subprocess.run(['g++','-std=c++17','-O3',str(Path(__file__).with_name('ward_incidence_rank.cpp')),'-o',str(exe)],check=True)
        with inp.open('w') as f:
            f.write(f'{len(rows)} {N} {p}\n')
            for row in rows:
                entries=[]
                for j,v in row.items():
                    q=Fraction(str(v));assert q.denominator%p
                    z=q.numerator*pow(q.denominator,-1,p)%p
                    if z:entries.append((j,z))
                f.write(str(len(entries))+' '+' '.join(f'{j} {v}' for j,v in entries)+'\n')
        with inp.open() as f:
            out=subprocess.run([str(exe)],stdin=f,text=True,capture_output=True,check=True)
        rr,updates,peak=map(int,out.stdout.split())
    assert rr==rec['ward_rank']
    ans=dict(scope='full original scalar Ward rows; independent modular lower bound',rows=len(rows),coordinates=N,prime=p,rank=rr,free=N-rr,row_digest=digest,updates=updates,peak_support=peak,score_credit=0)
    output.write_text(json.dumps(ans,indent=2)+'\n');print(ans,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['control','rank','affine'])
    p.add_argument('--receipt',type=Path);p.add_argument('--cache',type=Path);p.add_argument('--output',type=Path)
    a=p.parse_args()
    if a.mode=='control':control()
    else:
        bound()
        assert a.receipt and a.output
        if a.mode=='rank':rank(a.receipt,a.output)
        else:
            assert a.cache
            import scalar_incidence_affine as s
            s.affine(a.receipt,a.output,a.cache)
