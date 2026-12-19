"""Consume the authenticated complete old seed packet, not a new scan.

Test literal Ward equations on actual descendants and compute complete
original matter RHS rows incident on the already verified old value.
Every row contains all seven active scalar positions and all five old
columns. A nonzero row is not a cohomology or augmented rank decision.
"""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
from collections import Counter
from functools import cache
import argparse, json, os, subprocess, sys

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'f4_seventh_extension_20261212'
sys.path.insert(0,str(OLD))
from prepare import c, read_native
from read_kernel import kernel

def run(*args,**kw):
    return subprocess.run(list(map(str,args)),check=True,**kw)
def digest(p):
    return sha256(p.read_bytes()).hexdigest()
def word(m):
    return tuple(i for i in range(52) if m>>i&1)
def mask(w):
    return sum(1<<i for i in w)
def signed(w):
    if len(set(w))!=len(w):
        return (),0
    return tuple(sorted(w)),(-1)**sum(x>y for i,x in enumerate(w) for y in w[i+1:])

data=read_native()
br=[[{} for _ in range(52)] for _ in range(52)]
for i,j,row in data['brackets']:
    br[i][j]=dict(row)
    br[j][i]={k:-v for k,v in row}
inv=[(i,j,int(2*Fraction(v))) for i,j,v in data['inverse']]
assert all(2*Fraction(v)==int(2*Fraction(v)) for i,j,v in data['inverse'])

@cache
def fan(a,b):
    out=Counter()
    for i,j,d in inv:
        for u,x in br[i][a].items():
            for v,y in br[j][b].items():
                out[u,v]+=d*x*y
                out[v,u]+=d*x*y
    return {k:v for k,v in out.items() if v}

def row(a,b,x,y,u,v):
    out=Counter()
    def put(c,X,Y,m):
        X,s=signed(X);Y,t=signed(Y)
        if not s*t:
            return
        for (p,q),f in fan(a,c).items():
            U,i=signed((p,)+u);V,j=signed((q,)+v)
            if i*j:
                out[mask(X),mask(Y),mask(U),mask(V)]+=m*s*t*f*i*j
    put(b,x,y,3)
    for k in range(3):
        put(x[k],x[:k]+(b,)+x[k+1:],y,1)
        put(y[k],x,y[:k]+(b,)+y[k+1:],1)
    return {k:v for k,v in out.items() if v}

def action(w,e):
    out=Counter()
    for j,a in enumerate(w):
        for b,v in br[e][a].items():
            z,s=signed(w[:j]+(b,)+w[j+1:])
            if s:
                out[z]+=s*v
    return {k:v for k,v in out.items() if v}

def pair_action(p,e):
    out=Counter()
    for i in range(2):
        for w,v in action(p[i],e).items():
            q=list(p);q[i]=w
            out[tuple(q)]+=v
    return {k:v for k,v in out.items() if v}

def old_values(keys):
    keys=sorted(set(keys))
    query=''.join(' '.join(map(str,k))+'\n' for k in keys)
    raw=run('./eval-old','--old',input=query,text=True,capture_output=True,timeout=180).stdout
    rows=[tuple(map(Fraction,s.split())) for s in raw.splitlines()]
    assert len(rows)==len(keys) and all(len(v)==5 for v in rows)
    return dict(zip(keys,rows))

def sum_row(R,values):
    return tuple(sum(v*values[k][j] for k,v in R.items()) for j in range(5))

def main():
    assert __debug__
    sys.set_int_max_str_digits(0)
    ap=argparse.ArgumentParser()
    ap.add_argument('--work',required=True,type=Path)
    ap.add_argument('--packet',required=True,type=Path)
    a=ap.parse_args()
    packet=a.packet.resolve()
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    import shutil
    prior=json.loads((packet/'old-evaluation-receipt.json').read_text())
    olddata=kernel()
    assert sha256(olddata).hexdigest()==prior['kernel_sha256']
    from rebuild import TYPES
    assert set(prior['inputs'])==set(TYPES)
    for t,pins in prior['inputs'].items():
        assert digest(packet/'exact'/t)==pins['ghost_sha256']==TYPES[t]['sha256']
        assert digest(packet/'qx'/t)==pins['scalar_sha256']
    os.chdir(work)
    Path('kernel.txt').write_bytes(olddata)
    Path('full.txt').write_bytes((OLD/'full.txt').read_bytes())
    for d in ('exact','qx'):
        shutil.copytree(packet/d,work/d)
    run(sys.executable,OLD/'prepare.py')
    run('g++','-O3','-std=c++17','-I',OLD,HERE/'matter_old_evaluator.cpp',
        '-lgmpxx','-lgmp','-o','eval-old')
    top=next(s for s in prior['actual_old_control'].splitlines() if s.startswith('TOP ')).split()
    assert top[1:4]==['0040','0020','0103']
    X,U,V=map(int,top[4:7])
    x,u,v=map(word,(X,U,V))
    source_scalar=(x,x)
    source_ghost=(u,v)
    topkey=(X,X,U,V)
    assert any(old_values([topkey])[topkey])
    receipt={'old_input_count':len(TYPES),'kernel_sha256':prior['kernel_sha256'],
             'ward_checks':[],'matter_attempts':[],'score_change':0}
    def save():
        Path('actual-matter-receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    # Check the full invariant Ward identity for every literal descendant
    # of the selected ghost word under every one of the four simple F's.
    # Both input factors, both column species, all bracket replacements.
    for e,f in zip(data['raising'],data['lowering']):
        for g in sorted(pair_action(source_ghost,f)):
            R=Counter()
            for s,q in pair_action(source_scalar,e).items():
                R[tuple(map(mask,(*s,*g)))]+=q
            for z,q in pair_action(g,e).items():
                R[tuple(map(mask,(*source_scalar,*z)))]+=q
            R={k:v for k,v in R.items() if v}
            if not R:
                continue
            try:
                vals=old_values(R)
            except subprocess.TimeoutExpired:
                receipt['ward_checks'].append({'raising':e,'ghost':list(map(mask,g)),
                                               'terms':len(R),'status':'timeout'})
                save()
                continue
            assert not any(sum_row(R,vals)),('Ward identity failure',e,g)
            receipt['ward_checks'].append({'raising':e,'ghost':list(map(mask,g)),
                                           'terms':len(R),'status':'exact_zero'})
            save()
    # All reverse candidates incident through the same-column term on
    # the nonzero top old input. Unlike the previous control, b runs
    # over all 52 native colours. Rank candidates by maximum scalar
    # weight displacement only to bound this executed arithmetic test.
    candidates=[]
    def height(w):
        return c.scalar_product(w,c.rho2)
    for b in range(52):
        displacement=max([Fraction(0)]+[height(tuple(i-j for i,j in zip(c.weights[b],c.weights[t])))
                                         for t in x if b not in x or t==b])
        for a in range(52):
            f=fan(a,b)
            for p in u:
                for q in v:
                    if f.get((p,q),0):
                        u4=tuple(t for t in u if t!=p)
                        v4=tuple(t for t in v if t!=q)
                        candidates.append((displacement,a,b,u4,v4))
    candidates.sort()
    receipt['complete_same_column_incident_candidates']=len(candidates)
    receipt['candidate_order']='smallest maximum scalar weight displacement, then native colour/word order'
    # A bounded literal-row integration check; no assertion about any
    # untested row. Preserve attempted failures and retain all old types.
    for displacement,a,b,u4,v4 in candidates[:12]:
        R=row(a,b,x,x,u4,v4)
        source=(a,b,X,X,mask(u4),mask(v4))
        item={'source':source,'old_words':len(R),'displacement':str(displacement)}
        assert topkey in R and R[topkey]!=0
        try:
            vals=old_values(R)
            expected=sum_row(R,vals)
            raw=run('./eval-old','--matter',input=' '.join(map(str,source))+'\n',
                    text=True,capture_output=True,timeout=180).stdout
            actual=tuple(map(Fraction,raw.split()))
            assert len(actual)==5 and actual==expected
        except subprocess.TimeoutExpired:
            item['status']='timeout'
            receipt['matter_attempts'].append(item)
            save()
            continue
        item['status']='exact_nonzero' if any(actual) else 'exact_zero'
        item['values']=list(map(str,actual))
        receipt['matter_attempts'].append(item)
        receipt['last_complete_row']={'source':source,
             'old_word_terms':[[*k,q,*map(str,vals[k])] for k,q in sorted(R.items())],
             'coefficients':item['values']}
        save()
        if any(actual):
            break
    save()
    print('ACTUAL_DESCENDANT_AND_MATTER_RECEIPT '+json.dumps(receipt),flush=True)

if __name__=='__main__':
    main()
