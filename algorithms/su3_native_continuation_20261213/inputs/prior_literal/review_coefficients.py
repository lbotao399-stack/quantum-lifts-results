"""Independent coefficient review: adjacent swaps and direct diagonal products."""
from collections import Counter
from itertools import product, combinations
from functools import lru_cache as cache
import importlib,sys,json
from pathlib import Path
from hashlib import sha256
def parity(l):return 1-l[2]
@cache(None)
def normalize(w):
    rows=[];sign=1
    for tr in w:
        if len(tr)<2:return 0,()
        vals={};q=tr;s=1
        for _ in range(len(tr)):
            if q in vals and vals[q]!=s:return 0,()
            vals[q]=s
            if parity(q[0]) and sum(map(parity,q[1:]))%2:s=-s
            q=q[1:]+q[:1]
        a=min(vals);rows.append(a);sign*=vals[a]
    for i in range(len(rows)):
        for j in range(len(rows)-1):
            if rows[j]>rows[j+1]:
                if sum(map(parity,rows[j]))%2 and sum(map(parity,rows[j+1]))%2:sign=-sign
                rows[j],rows[j+1]=rows[j+1],rows[j]
    for a,b in zip(rows,rows[1:]):
        if a==b and sum(map(parity,a))%2:return 0,()
    return sign,tuple(rows)

def native_splits(l):
    a,b,t=l;S=tuple(range(t))
    for a1,b1 in product(range(a+1),range(b+1)):
        for r in range(t+1):
            for S1 in combinations(S,r):
                S2=tuple(x for x in S if x not in S1)
                x=(a1,b1,len(S1));y=(a-a1,b-b1,len(S2))
                if not sum(x) or not sum(y):continue
                e=(-1)**t*(-1)**(((len(S1)+1)%2)*(len(S2)%2))
                yield e,x,y

def derivative(w):
    out=Counter();phase=1
    for i,tr in enumerate(w):
        for j,l in enumerate(tr):
            for e,x,y in native_splits(l):
                s,v=normalize(w[:i]+(tr[:j]+(x,y)+tr[j+1:],)+w[i+1:])
                if s:out[v]+=phase*e*s
            if parity(l):phase=-phase
    return {k:v for k,v in out.items() if v}

def diagonal(w,letters):
    out=Counter()
    flat=tuple(l for tr in w for l in tr)
    for colours in product(range(3),repeat=len(w)):
        options=[]
        for tr,col in zip(w,colours):
            for l in tr:
                i=2*letters[l]
                options.append([(i+col,1)] if col<2 else [(i,-1),(i+1,-1)])
        for seq in product(*options):
            odd=[];even=-1;coef=1
            for (i,c),l in zip(seq,flat):
                coef*=c
                if parity(l):
                    if i in odd:coef=0;break
                    k=sum(x>i for x in odd)
                    if k%2:coef=-coef
                    odd.append(i)
                else:even=i
            if coef:
                mask=sum(2**i for i in odd)
                out[mask,even]+=coef
    return {k:v for k,v in out.items() if v}

def native_check(letters):
    root=Path(__file__).resolve().parents[2]
    path=root/'algorithms/su3_independent_prime_20261118/runtime/work/cluster-next-v2.nosync/work/so8-bmn/vendor/fortuity/full/letters.py'
    assert sha256(path.read_bytes()).hexdigest()=='0b3561e55f22d5135f2a04ba2996f1652e92af135556a7388fd423974072c8c5'
    spec=importlib.util.spec_from_file_location('pinned_native_letters',path)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    for a,b,t in letters:
        native=Counter((e,(x[0],x[1],len(x[2])),(y[0],y[1],len(y[2]))) for e,x,y in mod.Q_letter((a,b,tuple(range(t)))))
        assert native==Counter(native_splits((a,b,t)))

def run(a,b,t,hi):
    m=importlib.import_module('mixed' if t else 'pure')
    weight=(a,b,t) if t else (a,b)
    ls=[(i,j,k) for i in range(a+1) for j in range(b+1) for k in range(t+1) if i+j+k]
    letters={l:i for i,l in enumerate(ls)}
    native_check(ls)
    tr3=lambda w:w if t else tuple(tuple((*l,0) for l in tr) for tr in w)
    tr2=lambda w:w if t else tuple(tuple(l[:2] for l in tr) for tr in w)
    rows=[]
    for n in range(3,hi+1):
        words,rels,d,c=m.space(weight,n,1009,0)
        count=cartan_count=0
        for w in words:
            w3=tr3(w)
            assert normalize(w3)==(1,w3)
            result=derivative(w3)
            assert {tr2(k):v for k,v in result.items()}==m.differential(w,0)
            count+=1
            if n>=4:
                new=diagonal(w3,letters)
                old=m.cartan(w,{tr2(((l,),))[0][0]:v for l,v in letters.items()},0)
                if t: expected={mask*(2*len(letters)+1)+even+1:c for (mask,even),c in new.items()}
                else: expected={mask:c for (mask,even),c in new.items()}
                assert old==expected,(w,old,expected)
                cartan_count+=1
        rows.append({'length':n,'literal_derivatives':count,'diagonal_polynomials':cartan_count})
    return {'weight':[a,b,t],'rows':rows}
if __name__=='__main__':print(json.dumps(run(*map(int,sys.argv[1:])),indent=2))
