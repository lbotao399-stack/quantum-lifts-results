"""Transport all 21 independently reviewed 1014/1 or 1014/2 native matter witnesses to its literal ghost-contracted scalar coordinates.

Uses exact literal coefficient evaluations on the complete scalar space,
never drops a homogeneous column. Reuses authenticated independent original-row review and checks
factor kernel, prescribed affine data and all redundant bridge evaluations.
"""
import gzip,json,sys,zipfile,hashlib,shutil
from review_streamed_full_affine import scan
from pathlib import Path
from itertools import combinations,product
from functools import cache
from flint import fmpq as Q,fmpq_mat as Mat
from ACTUAL_TYPE_MATTER import (
    action,add,canonical_add,strow,c,data,weight,signed,word,wedge_metric,triples
)
sys.set_int_max_str_digits(0)
root=Path(sys.argv[1])
label=sys.argv[2]
target=tuple(map(int,label))
ns=int(sys.argv[3])
requested_column=int(sys.argv[4])
assert requested_column in (1,2)
pins=json.loads((Path(__file__).resolve().parent/'1014-remaining-block-rank-accepted-receipt.json').read_text())
assert pins['review_run']==50461141773
pin,=[p for p in pins['columns'] if p['column']==requested_column]
def read_one(path,suffix):
    with zipfile.ZipFile(path) as z:
        paths=[p for p in z.namelist() if p.endswith(suffix)]
        assert len(paths)==1,(path,suffix,paths)
        return z.read(paths[0])
def mat(a):return Mat(a)
def serial(a):return [[str(a[i,j]) for j in range(a.ncols())] for i in range(a.nrows())]
# The full archive is independently reviewed; authenticate both raw ZIPs.
for name,digest in [('affine.zip',pin['producer_zip_sha256']),('review.zip',pin['review_zip_sha256'])]:
    with (root/name).open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()==digest
review=json.loads(read_one(root/'review.zip','review.json'))
assert (review['rank'],review['left_rank'],review['old_rank'],review['exact_residual_checks'])==(235855,235853,3,17853150)
assert label=='1014' and ns==100
assert review['constraints']==pin['constraints']
path=root/'affine.json'
with zipfile.ZipFile(root/'affine.zip') as z:
    names=[n for n in z.namelist() if n.rsplit('/',1)[-1]=='affine.json']
    assert len(names)==1
    with z.open(names[0]) as inp,path.open('wb') as out:shutil.copyfileobj(inp,out)
keys={'status','terminal','kernel_sha256','ghost','basis','ward_rank','all_kernel_witnesses','augmented_rank','full_free_coordinates','left_rank','exact_full_residual_checks'}
actual={}
for key,i,v in scan(path,keys):
    if i is None:actual[key]=v
    elif i!=-1:actual.setdefault(key,[]).append(v)
    else:assert len(actual.get(key,[]))==v

assert actual['status']=='complete_exact_type_system'
assert tuple(actual['terminal'])==target
assert actual['kernel_sha256']=='62e6a5a5cfbb1043eb9cd74be5dd54f3317fbe3657e2c7a07401012502754e72'
ng=actual['ghost'].get('complete_columns',1)
col=actual['ghost'].get('column',0)
assert ng==3 and col==requested_column
basis=[tuple(map(tuple,t)) for t in actual['basis']]
assert basis==sorted(triples(tuple(-x for x in target)))
N=len(basis)
assert actual['ward_rank']==N-ns
ix={t:j for j,t in enumerate(basis)}
assert len(ix)==N
W=[{int(j):Q(v) for j,v in z} for z in actual['all_kernel_witnesses']]
assert len(W)==N+5-actual['augmented_rank']
free=actual['full_free_coordinates']
assert len(free)==len(W)
assert all(w.get(j,0)==(i==k) for i,w in enumerate(W) for k,j in enumerate(free))
# Exact original row residuals and full rank are already certified on this
# identical authenticated archive. Do not duplicate that expensive review.
assert actual['exact_full_residual_checks']==review['exact_residual_checks']
assert (N,actual['ward_rank'],actual['left_rank'],actual['augmented_rank'])==(235871,235771,235853,235855)
assert len(W)==21
print('REUSED_AUTHENTICATED_ORIGINAL_RESIDUALS',label,review['exact_residual_checks'],flush=True)
@cache
def dual(w):
    out={}
    for terms in product(*[[(a,Q(str(v))) for (i,a),v in c.inverse.items() if i==x] for x in w]):
        t,s=signed(tuple(a for a,v in terms))
        if not s:continue
        value=Q(s)
        for a,v in terms:value*=v
        add(out,t,value)
    assert all(weight(z)==tuple(-x for x in weight(w)) for z in out)
    assert sum(v*Q(str(wedge_metric(t,w))) for t,v in out.items())==1
    return out
ls=iter((root/'bridge.txt').read_text().splitlines())
assert next(ls)==f'BRIDGE {label} {ns}'
plan=(root/'plans.txt').read_text().splitlines()
assert next(ls)=='PLAN '+plan[0]
for line in plan[1:]:assert next(ls)==line
low=[]
labels=[(0,0,0,0),(0,0,0,2),(0,1,0,0),(2,0,0,0),(0,0,2,0)]
for b in range(5):
    f=next(ls).split();assert f[:2]==['L',str(b)]
    count=int(f[2]);assert len(f)==3+2*count
    l={word(int(f[i])):int(f[i+1]) for i in range(3,len(f),2)}
    assert len(l)==count and all(weight(t)==tuple(-a for a in labels[b]) for t in l)
    for e in data['lowering']:
        z={}
        for t,a in l.items():
            for v,x in action(t,e).items():add(z,v,a*x)
        assert not z
    low.append(l)
def evaluation(b,x,y):
    z={}
    for t,a in low[b].items():
        for u,v in dual(x).items():
            for w,k in dual(y).items():
                canonical_add(z,(t,u,w),a*v*k)
    z=strow(z);assert set(z)<=set(ix)
    coeff=[(ix[t],Q(str(a))) for t,a in z.items()]
    return [sum(a*w.get(j,0) for j,a in coeff) for w in W]
A=[];M=[];extra=[];seen=set()
for line in ls:
    f=line.split()
    if f[0]=='END':
        assert [int(i) for i in f[1:]]==[len(A),len(extra)]
        break
    typ,b,x,y=f[:4];b=int(b);x=word(int(x));y=word(int(y))
    key=(b,x,y);assert key not in seen;seen.add(key)
    a=[Q(t) for t in f[4:]];assert len(a)==ns and any(a)
    m=evaluation(b,x,y)
    if typ=='P':A.append(a);M.append(m)
    else:assert typ=='C';extra.append((a,m))
else:raise ValueError('missing end')
assert not list(ls) and len(A)==ns
A=mat(A);M=mat(M)
assert A.det()
S=A.inv()*M
assert A*S==M
for a,m in extra:assert mat([a])*S==mat([m])
# S is the entire contracted scalar witness; do not divide by a diagonal Gram entry.
paired=S
O=mat([[w.get(N+i,0) for w in W] for i in range(5)])
hom=[j for j in range(len(W)) if not any(O[i,j] for i in range(5))]
old=[j for j in range(len(W)) if j not in hom]
assert len(hom)==N-actual['left_rank']
assert len(old)==O.rank()
H=mat([[paired[i,j] for j in hom] for i in range(ns)])
P=mat([[paired[i,j] for j in old] for i in range(ns)])
B=mat([[O[i,j] for j in old] for i in range(5)])
assert H.rank()==len(hom)
assert mat([[paired[i,j] for j in range(len(W))] for i in range(ns)]+[[O[i,j] for j in range(O.ncols())] for i in range(O.nrows())]).rank()==len(W)
# Complete original raw factor matrix, in seed-major ordering.
ll=(root/'kernel.txt').read_text().splitlines()
width,k=map(int,ll.pop(0).split());assert k==ns
K=[list(map(Q,l.split())) for l in ll]
assert len(K)==width and all(len(z)==ns for z in K)
f=read_one(root/'factor.zip','matter-seeds.txt.gz')
assert hashlib.sha256(f).hexdigest()=='41bf757649cd7178b87d76e5ca33644ec924ffccfb538d0235564c2fd1fd58af'
lines=iter(gzip.decompress(f).decode().splitlines())
prefix='I '+' '.join(map(str,target))+' '
for l in lines:
    if l.startswith(prefix):
        assert l==prefix+f'{width} {ns} {ng}';break
else:raise ValueError('missing factor block')
rows=[];offset=0
for j in range(53):
    s=next(lines).split();assert s[0]=='S'
    i,cp,o,d,n,r=map(int,s[1:]);assert i==j and o==offset
    offset+=cp*d
    for _ in range(n):assert next(lines).split()[0]=='C'
    for _ in range(r):
        s=next(lines).split();assert s[0]=='R'
        v=list(map(int,s[3:]));assert len(v)==d
        for copy in range(cp):
            rows.append([sum(v[h]*K[o+h*cp+copy][k] for h in range(d)) for k in range(ns)])
assert offset==width
C=mat(rows)
assert C.rank()==ns-len(hom)
assert C*H==Mat(C.nrows(),len(hom))
# Keep every allowed old direction; impose the prescribed family in the
# common augmented solve, not independently by choosing a particular old lift.
result={'status':'complete_contracted_ghost_column_bridge','terminal':target,
    'ghost_column':col,'complete_ghost_columns':ng,
    'scope':'all contracted scalar and old witnesses for this literal ghost column',
    'scalar_coordinates':ns,'native_standard_coordinates':N,'raw_coordinates':width,
    'bridge_literal_independent_rows':ns,'additional_exact_row_checks':len(extra),
    'old_rank':len(old),'homogeneous_dimension':len(hom),
    'factor_rank':C.rank(),'factor_rows':C.nrows(),
    'factor_homogeneous_zero_checks':C.nrows()*len(hom),
    'original_residual_checks':actual['exact_full_residual_checks'],
    'original_residual_review_artifact':pin['review_artifact'],
    'original_residual_review_reused':True,
    'all_contracted_witnesses':serial(S),'all_old_coordinates':serial(O),
    'homogeneous_contracted_columns':serial(H),
    'old_particular_contracted_columns':serial(P),
    'old_admissible_basis':serial(B),'factor_rhs_old_basis':serial(C*P),
    'score_credit':0}
(root/'contracted-bridge-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)},indent=2))
