"""Transport every archived native matter witness to the complete paired scalar coordinates.

Uses exact literal coefficient evaluations on the complete scalar space,
never drops a homogeneous column. Independently rechecks original rows,
factor kernel, prescribed affine data and all redundant bridge evaluations.
"""
import gzip,json,sys,zipfile,hashlib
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
def read_one(path,suffix):
    with zipfile.ZipFile(path) as z:
        paths=[p for p in z.namelist() if p.endswith(suffix)]
        assert len(paths)==1,(path,suffix,paths)
        return z.read(paths[0])
def mat(a):return Mat(a)
def serial(a):return [[str(a[i,j]) for j in range(a.ncols())] for i in range(a.nrows())]
actual=json.loads(read_one(root/'matter.zip','type-matter-receipt.json'))
assert actual['status']=='complete_exact_type_system'
assert tuple(actual['terminal'])==target
assert actual['kernel_sha256']=='62e6a5a5cfbb1043eb9cd74be5dd54f3317fbe3657e2c7a07401012502754e72'
assert actual['ghost'].get('complete_columns',1)==1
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
rows=actual['original_rows']
for row in rows:
    r=[(int(j),Q(v)) for j,v in row]
    for w in W:assert not sum(v*w.get(j,0) for j,v in r)
assert len(rows)==len(actual['row_labels'])
assert len(rows)*len(W)==actual['exact_full_residual_checks']
print('ORIGINAL_RESIDUALS',label,len(rows)*len(W),flush=True)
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
ghost=[(tuple(u),tuple(v),Q(a)) for u,v,a in actual['ghost']['tensor']]
assert len(ghost)==actual['ghost']['nonzero_tensor_words']
theta=[(int(j),-int(s)) for j,s in data['longest_weyl']]
def mirror(w):
    t,s=signed(tuple(theta[i][0] for i in w))
    for i in w:s*=theta[i][1]
    return t,s
norm=Q(0)
for u,v,a in ghost:
    tu,s=mirror(u);tv,t=mirror(v)
    for x,y,b in ghost:
        norm+=a*b*s*t*Q(str(wedge_metric(tu,x)))*Q(str(wedge_metric(tv,y)))
assert norm>0
paired=mat([[S[i,j]/norm for j in range(len(W))] for i in range(ns)])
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
        assert l==prefix+f'{width} {ns} 1';break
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
# Solve the three actual columns in the *entire* allowed old family.
family=json.loads(Path(__file__).with_name('actual-old-affine-family.json').read_text())
F=mat([list(map(Q,v)) for v in [family['particular_for_ratio'],*family['old_homogeneous_basis']]]).transpose()
assert F.rank()==3
for pick in combinations(range(5),len(old)):
    b=mat([[B[i,j] for j in range(len(old))] for i in pick])
    if b.det():
        coeff=b.inv()*mat([[F[i,j] for j in range(3)] for i in pick])
        break
else:raise ValueError('no old coordinate minor')
assert B*coeff==F
PF=P*coeff
result={'status':'complete_single_ghost_coordinate_bridge','terminal':target,
    'scope':'all matter witnesses in paired scalar basis; differentiated-scalar coupling and composed compatibility remain open',
    'scalar_coordinates':ns,'native_standard_coordinates':N,'raw_coordinates':width,
    'bridge_literal_independent_rows':ns,'additional_exact_row_checks':len(extra),
    'ghost_contravariant_norm':str(norm),'old_rank':len(old),
    'homogeneous_dimension':len(hom),'factor_rank':C.rank(),'factor_rows':C.nrows(),
    'factor_homogeneous_zero_checks':C.nrows()*len(hom),
    'original_residual_checks':actual['exact_full_residual_checks'],
    'all_paired_witnesses':serial(paired),'all_old_coordinates':serial(O),
    'homogeneous_paired_columns':serial(H),'old_particular_paired_columns':serial(P),
    'old_admissible_basis':serial(B),'actual_prescribed_three_paired_columns':serial(PF),
    'factor_rhs_prescribed_three_columns':serial(C*PF),'score_credit':0}
(root/'bridge-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)},indent=2))
