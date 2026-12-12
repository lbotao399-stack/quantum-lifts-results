"""Check polarized finite-colour ranks and reconstruct the native charge manifest."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run, check_output
from math import factorial
import json
import os
from characters import cols, character, cycle
from schur_characters import branching, partitions

HERE = Path(__file__).resolve().parent
TAG = {3:'su3-two-degree14-rotations', 4:'su4-complete-level24'}
BASE = {3:(7364,6014,4171675),4:(5543,4403,3912045)}
BOUND = {3:30,4:28}
EXT = {3:'4333',4:'42222'}
P = 10559

def digest(data): return sha256(data).hexdigest()
def canonical(a): return (json.dumps(a,separators=(',',':'),sort_keys=True)+'\n').encode()
def shape(s): return tuple(int(i,16) for i in s)
def code(s): return ''.join(format(i,'x') for i in s)
def jmin(s): return 2*sum(s)+sum(max(0,x-3) for x in s[:2])
def level(w): return 2*sum(w)+sum(w[:2])
def charges(n):
    for a in range(BOUND[n]//3+1):
        for b in range((BOUND[n]-3*a)//3+1):
            k=(BOUND[n]-3*(a+b))//2
            for c in range(k+1):
                for d in range(k-c+1):
                    for e in range(k-c-d+1): yield (a,b,c,d,e)

def prior(folder,n):
    pins={}
    def read(f):
        raw=(folder/(f+'.json')).read_bytes()
        pins[f+'.json']=digest(raw)
        return json.loads(raw)
    table=read(TAG[n]+'-charges')
    before={tuple(w):h for w,h,permanent in table['exact_ordinary_charges'] if permanent}
    assert len(before)==len(table['exact_ordinary_charges'])
    assert (len(list(charges(n))),len(before),sum(before.values()))==BASE[n]
    data=read(TAG[n]+'-stable-products')
    defects={tuple(s):i for s,i in data['diagram_fortuity']}
    quotient={tuple(s):i for s,i in data['diagram_product_quotients']}
    known={}
    def record(s,h):
        assert h>=0 and known.setdefault(s,h)==h
    # Recover only the multiplicities that occur in previously classified native charges.
    equations=[(branching(w),h) for w,h in before.items() if sum(w)>=15-n]
    while True:
        initial=len(known)
        for coeff,y in equations:
            unknown=coeff.keys()-known.keys()
            if len(unknown)>1: continue
            residual=y-sum(m*known[s] for s,m in coeff.items() if s in known)
            if not unknown: assert residual==0
            else:
                s,=unknown
                assert residual%coeff[s]==0
                record(s,residual//coeff[s])
        if len(known)==initial: break
    assert all(coeff.keys()<=known.keys() for coeff,_ in equations)
    for label,key in [('taylor-hooks','hooks'),('full-window-hooks','new_diagrams')]:
        for r in read('su%d-'%n+label)[key]:
            if r['degree']>=15-n:
                s=(r['first_row'],)+(1,)*(r['degree']-r['first_row'])
                record(s,sum(x[-2] for x in r['sectors']))
    for r in read(TAG[n]+'-lengths')['diagrams']:
        record(tuple(r['diagram']),sum(r['by_length']))
    return before,known,defects,quotient,pins

@cache
def signed_cycles(t,w):
    if not t: return int(not any(w))
    total=0
    for i,k in enumerate(w):
        if k>=t[0]:
            rem=w[:i]+(k-t[0],)+w[i+1:]
            total+=(-1 if i>=2 and t[0]%2==0 else 1)*signed_cycles(t[1:],rem)
    return total

@cache
def signed_check(w):
    # Supertrace of a slot permutation on a fixed-weight tensor power.
    q=sum(w)
    coeff=[(c,m*signed_cycles(c,w)) for c,m in cycle(q).items() if signed_cycles(c,w)]
    for s in partitions(q):
        raw=sum(m*character(s,c) for c,m in coeff)
        assert raw==factorial(q)*branching(w).get(s,0)
    return True

def compact(rows,n,p):
    out=[]
    for r in rows:
        assert r.get('n',n) in (3,4) and r['p']==p
        if 'differentials' in r:
            for z in r['differentials']:
                if 'maximal' in z: continue
                a,b=z.pop('rows'),z.pop('cols')
                assert len(a)==len(set(a))==z['rank']==len(b)==len(set(b))
                assert all(0<=x<z['target'] for x in a) and all(0<=x<z['source'] for x in b)
                assert 0<z['det']<p
                if a:z['pivots']=digest(canonical([a,b]))
            out.append(r)
        else:
            a,b=r.pop('rows'),r.pop('cols')
            assert len(a)==len(set(a))==len(b)==len(set(b))==r.get('rank',r.get('joined'))
            assert 0<r['det']<p
            if 'rank' in r:
                assert all(0<=x<r['ambient'] for x in a) and all(0<=x<r['candidates'] for x in b)
            if a:r['pivots']=digest(canonical([a,b]))
            out.append(r)
    return out

def replay(root,job):
    exe='census' if job['type'] in ('cohomology','lower') else 'products'
    target=root/exe
    if not target.exists():
        run([os.environ.get('CXX','g++'),'-std=c++17','-O3','-march=native',str(HERE/(exe+'.cpp')),'-o',str(target)],check=True)
    args=[str(target),str(job['p']),str(job['n'])]
    if job['type']=='finite': args.append('finite')
    raw=check_output(args+job['args'])
    return receipt(job['type'],job['n'],job['p'],job['args'],raw)

def receipt(kind,n,p,args,raw):
    rows=compact([json.loads(x) for x in raw.splitlines()],n,p)
    data={'type':kind,'n':n,'p':p,'args':args,'raw_sha256':digest(raw)}
    if kind in ('cohomology','lower'): data['ranks']=rows
    elif kind=='relations': data['ranks']=[r for r in rows if r['Y'] in (5,7)]
    elif kind=='finite':
        data['ranks']=[rows[-1]]
    else:
        data['ranks']=[r for r in rows if r['diagram'] in args and r['rank']>0]
    return data

def inside(a,b):return len(a)<=len(b) and all(x<=y for x,y in zip(a,b))
def lr(a,b,s):
    z=sum(character(a,c)*character(b,d)*character(s,c+d)*m*h
          for c,m in cycle(sum(a)).items() for d,h in cycle(sum(b)).items())
    e=factorial(sum(a))*factorial(sum(b))
    assert z%e==0
    return z//e
def symmetric_square(a,s):
    x=sum(character(a,c)*character(s,tuple(2*k for k in c))*m for c,m in cycle(sum(a)).items())
    assert x%factorial(sum(a))==0
    d=lr(a,a,s)+x//factorial(sum(a))
    assert d%2==0
    return d//2

def formal_dimension(s):
    assert lr((5,5),(1,1),s)==int(s==(6,5,1))
    total=0
    for i in range(2,8):
        for j in range(i,8):
            k=12-i-j
            if k<3: break
            a,b,c=(i-1,1),(j-1,1),(k-2,1,1)
            total+=sum((symmetric_square(a,t) if a==b else lr(a,b,t))*lr(t,c,s)
                       for t in partitions(i+j) if inside(t,s))
    assert total=={(5,5,2):11,(6,5,1):8}[s]
    return total

def check(folder,n,jobs):
    before,known,defects,quotient,pins=prior(folder,n)
    unresolved=set(charges(n))-before.keys()
    unknown=set().union(*(branching(w) for w in unresolved))-known.keys()
    assert len(unknown)=={3:91,4:71}[n]
    h={}
    products=defaultdict(dict)
    finite={}
    lower_ranks={}
    relations=defaultdict(list)
    for job in jobs:
        if job['n']!=n: continue
        for r in job['ranks']:
            s=shape(r['diagram'])
            if job['type'] in ('cohomology','lower'):
                assert (s in unknown) == (job['type']=='cohomology')
                q=sum(s)
                rows=r['differentials']
                assert [a['Y'] for a in rows]==list(range(q+1))
                chain=[cols(n,s,y) for y in range(q+1)]
                for y,a in enumerate(rows):
                    assert a['source']==sum(chain[y]) and a['target']==(sum(chain[y+1]) if y<q else 0)
                    assert a['source']-a['rank']-(rows[y-1]['rank'] if y else 0)==a['h']>=0
                    if a.get('maximal'):
                        assert s[0]>=n and y>=q-1 and a['rank']==a['target']
                    else: assert 0<a['det']<r['p']
                e=[sum((-1)**y*a[i] for y,a in enumerate(chain)) for i in (0,1)]
                heights=[a['h'] for a in rows]
                assert sum(heights)==sum(map(abs,e)),(s,e,heights)
                assert [sum(heights[1::2]),sum(heights[::2])]==[-e[0],e[1]]
                if job['type']=='lower':
                    lower_ranks[code(s)]=heights[5]
                else: assert h.setdefault(s,heights)==heights
            elif job['type']=='relations':
                assert n==3 and 0<r['det']<r['p']
                if r['Y']==5:
                    assert r['n']==3 and r['rank']==lower_ranks[code(s)]==r['candidates']-1
                else:
                    assert r['n']==4 and r['rank']=={(5,5,2):3,(6,5,1):2}[s] and r['Y']==7
                    relations[s].append(r['rank'])
            elif job['type']=='finite':
                assert n==3 and r['diagram'] in ('4333','552','43331')
                y=7 if r['diagram']=='552' else 9
                assert r['dim']==sum(cols(n,s,y)) and r['joined']+r['outgoing']+int(r['diagram']=='552')==r['dim']
                assert 0<r['det']<r['p']
                assert finite.setdefault(s,r['joined']-r['incoming'])==r['joined']-r['incoming']
            else:
                assert 0<r['det']<r['p']
                assert products[s].setdefault(r['Y'],r['rank'])==r['rank']
    extra=shape(EXT[n])
    assert extra in known
    old_heights=next(a['by_length'] for a in json.loads((folder/(TAG[n]+'-lengths.json')).read_text())['diagrams'] if tuple(a['diagram'])==extra)
    if n==3:
        old6222=next(a['by_length'] for a in json.loads((folder/(TAG[n]+'-lengths.json')).read_text())['diagrams'] if a['diagram']==[6,2,2,2])
        assert sum(old6222)==known[shape('6222')]
        defects[shape('6222')]=quotient[shape('6222')]=0
        assert [products[shape('6222')].get(i,0) for i in range(len(old6222))]==old6222
    for s,v in {**h,extra:old_heights}.items():
        lower=[products[s].get(i,0) for i in range(len(v))]
        if s in finite or (n==3 and code(s)=="651"):
            y=7 if code(s) in ("552","651") else 9
            if y==7:
                assert lower_ranks=={'521':3,'422':2,'421':2}
                assert len(relations[s])==2 and formal_dimension(s)-min(relations[s])==finite.get(s,lower[y])==lower[y]==v[y]-1
                defects[s]=quotient[s]=1
                lower[y]+=1
            else:
                assert lower[y]+1==finite[s]
                lower[y]=finite[s]
        if n==3 and s==(7,5):
            assert lower[7]==0 and v[7]==1
            lower[7]=1
            defects[s]=quotient[s]=1
        assert lower==v,(s,lower,v)
        known[s]=sum(v)
        assert defects.setdefault(s,0)==quotient.setdefault(s,0)==int(n==3 and code(s) in ('552','651','75'))
    # The prior table and the newly completed Schur multiplicities determine
    # classical cohomology and product subspaces. Use the two translation ranks
    # on each space separately to recover their intersection.
    marginals={tuple(w):(dim,prod) for w,dim,_,_,prod,_ in
               json.loads((folder/(TAG[n]+'-stable-products.json')).read_text())['charges']}
    marginals[(0,0,0,0,0)]=(0,0)
    totals={}
    bylevel=defaultdict(Counter)
    decided=[]
    for w in sorted(unresolved):
        parts=branching(w)
        if not parts.keys()<=known.keys(): continue
        assert signed_check(tuple(sorted(w[:2],reverse=True)+sorted(w[2:],reverse=True)))
        total=sum(k*known[s] for s,k in parts.items())
        defect=sum(k*defects[s] for s,k in parts.items())
        codim=sum(k*quotient[s] for s,k in parts.items())
        assert all(not defects[s] or s in ((5,5,2),(6,5,1),(7,5)) for s in parts)
        assert all(not quotient[s] or s in ((5,5,2),(6,5,1),(7,5)) or len(s)==1 or s[1]==1 for s in parts)
        marginals[w]=(total,total-codim)
        totals[w]=(total,defect,codim)
    for w,(total,defect,codim) in totals.items():
        a,b,*theta=w
        parent=[(a-i,b-j,*theta) for i,j in ((1,0),(0,1),(1,1))]
        if any(min(t)>=0 and t not in marginals for t in parent):continue
        tr,inter=(sum(sign*marginals.get(t,(0,0))[i] for sign,t in zip((1,1,-1),parent)) for i in range(2))
        assert 0<=inter<=min(total-codim,tr) and 0<=tr-inter<=codim
        # Conservative all-order test. Each possible incoming source has
        # graviton completions, or belongs to the previously certified table.
        protected=True
        for r in range(1,min(a,b)+1):
            source=(a-r,b-r,*(x+r for x in theta))
            if source not in before and source not in totals:protected=False
        if not protected:continue
        decided.append([w,total,total-defect,total-codim,tr,inter,codim-tr+inter])
        bylevel[level(w)].update(charges=1,dimension=total,stable=total-defect,proper=total-codim,
                                 translations=tr,intersection=inter,quotient=codim-tr+inter)
    levels={}
    for j in sorted(bylevel):
        old=[v for w,v in before.items() if level(w)==j]
        row=dict(bylevel[j])
        row['known_after']=len(old)+row['charges']
        row['dimension_after']=sum(old)+row['dimension']
        row['charges_in_level']=sum(level(w)==j for w in charges(n))
        levels[j]=row
    return dict(n=n,prior_sha256=pins,new_diagrams=len(h),
                remaining_diagrams=sorted(code(s) for s in unknown-h.keys()),
                levels=levels,charges_after=len(before)+len(decided),
                dimension_after=sum(before.values())+sum(v[1] for v in decided),
                new_columns=['dotted_first','classical_and_permanent','stable','proper','translations','product_intersection','joint_quotient'],
                new_charges=decided)

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('--prior',type=Path,default=HERE.parent/'su_full_jet_census_20261206'/'data')
    ap.add_argument('--replay',action='store_true')
    ap.add_argument('--receipts',type=Path,default=HERE/'receipts.json')
    ap.add_argument('--manifest',type=Path,default=HERE/'manifest.json')
    opts=ap.parse_args()
    jobs=json.loads(opts.receipts.read_text())
    if opts.replay:
        with TemporaryDirectory() as d:
            for j in jobs:assert replay(Path(d),j)==j
    summary=[check(opts.prior,n,jobs) for n in [3,4]]
    assert canonical(summary)==opts.manifest.read_bytes()
    for row in summary:print(row['n'],row['new_diagrams'],row['charges_after'],row['dimension_after'])

if __name__=='__main__':main()
