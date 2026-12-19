"""Bridge the complete actual 1202 covectors to the factored scalar basis.

No cochain restriction: the 29 literal evaluation rows form a square
coordinate isomorphism on the complete highest scalar space. The
additional rows and all homogeneous factor rows are checked exactly.
"""
import gzip,hashlib,json,sys,zipfile
from pathlib import Path
from itertools import product
from functools import cache
from flint import fmpq as Q, fmpq_mat as Mat
from ACTUAL_TYPE_MATTER import (
    action, add, canonical_add, strow, c, data, weight, signed,
    word, wedge_metric, minus, triples
)
sys.set_int_max_str_digits(0)
root=Path(sys.argv[1])
def read_zip(i,name,sha=None):
    with zipfile.ZipFile(root/f'{i}.zip') as z:
        b=z.read(name)
    if sha:assert hashlib.sha256(b).hexdigest()==sha
    return b
actual=json.loads(read_zip(16984163166,'affine.json'))
W0=json.loads(gzip.decompress(read_zip(16984163166,'ward-basis.json.gz')))
rhs=json.loads(read_zip(16961971322,'0/type-matter-receipt.json',
    'c40944b8b3c40c1a7edb3e705d25ea6ba6cfbd0cc589f1303b17fe7d988e0331'))
assert actual['status']=='complete_exact_type_system'
assert actual['terminal']==rhs['terminal']==[1,2,0,2]
assert actual['ward_rank']==9784 and actual['scalar_rank']==actual['augmented_rank']==9804
assert actual['scalar_homogeneous_dimension']==9 and not actual['old_constraints']
basis=[tuple(map(tuple,t)) for t in W0['basis']]
assert basis==[tuple(map(tuple,t)) for t in actual['native_scalar_basis']]
assert basis==sorted(triples((-1,-2,0,-2)))
assert len(basis)==9813 and W0['rank']==9784
W=[[Q(v) for v in row] for row in W0['vectors']]
free=W0['free']; assert len(free)==29
assert all(W[j][k]==(i==k) for i,j in enumerate(free) for k in range(29))
ix={w:i for i,w in enumerate(basis)}
# Metric dual words in the literal exterior basis. The determinant of
# the exterior metric is inverted by the exterior power of B^{-1}.
@cache
def dual(w):
    out={}
    for terms in product(*[[(a,Q(str(v))) for (i,a),v in c.inverse.items() if i==x] for x in w]):
        t,s=signed(tuple(a for a,v in terms))
        if not s:continue
        value=Q(s)
        for a,v in terms:value*=v
        add(out,t,value)
    return out
@cache
def checked_dual(w):
    d=dual(w)
    # Compare the entire relevant row of the inverse metric. Only words
    # of the matching weight can have a nonzero metric pairing.
    # Every entry is already the exterior power of the exact inverse.
    for z in d:assert weight(z)==tuple(-x for x in weight(w))
    assert sum(v*wedge_metric(t,w) for t,v in d.items())==1
    return d

ls=iter((root/'bridge.txt').read_text().splitlines())
assert next(ls)=='BRIDGE1202 29'
plan=read_zip(16887151104,'1202/plans.txt').decode().splitlines()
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
        for u,v in checked_dual(x).items():
            for w,k in checked_dual(y).items():
                canonical_add(z,(t,u,w),a*v*k)
    z=strow(z)
    assert set(z)<=set(ix)
    out=[Q(0)]*29
    for t,a in z.items():
        for i,v in enumerate(W[ix[t]]):
            if v:out[i]+=Q(str(a))*v
    return out
A=[];M=[];extra=[];seen=set()
for line in ls:
    f=line.split()
    if f[0]=='END':
        assert [int(i) for i in f[1:]]==[len(A),len(extra)]
        break
    typ,b,x,y=f[:4];b=int(b);x=word(int(x));y=word(int(y))
    key=(b,x,y);assert key not in seen;seen.add(key)
    a=[Q(t) for t in f[4:]];assert len(a)==29 and any(a)
    m=evaluation(b,x,y)
    if typ=='P':A.append(a);M.append(m)
    else:assert typ=='C';extra.append((a,m))
else:raise ValueError('missing end marker')
assert not list(ls) and len(A)==29
A=Mat(A);M=Mat(M)
assert A.det() and M.det()
T=A.inv()*M
assert A*T==M and T.det()
for a,m in extra:assert Mat([a])*T==Mat([m])
# Lift every native full-system witness; no representative is chosen.
X=[];old=[]
for v,g in zip(actual['native_scalar_witnesses'],actual['all_kernel_old_coordinates']):
    v=list(map(Q,v));s=[v[j] for j in free]
    for a,b in zip(W,v):assert sum(x*y for x,y in zip(a,s))==b
    X.append(s);old.append(list(map(Q,g)))
assert len(X)==14
assert old==[[Q(0)]*5 for _ in range(9)]+[[Q(i==j) for j in range(5)] for i in range(5)]
S=T*Mat(X).transpose()
# The terminal ghost is the complete highest vector in the original
# normalized seed convention. Its pairing on the same highest vector is
# the contravariant (theta) norm, not an arbitrary unit normalization.
assert rhs['ghost']['complete_columns']==1
ghost=[(tuple(u),tuple(v),Q(a)) for u,v,a in rhs['ghost']['tensor']]
assert len(ghost)==rhs['ghost']['nonzero_tensor_words']
theta=[(int(j),-int(s)) for j,s in data['longest_weyl']]
def mirror(w):
    t,s=signed(tuple(theta[i][0] for i in w))
    for i in w:s*=theta[i][1]
    return t,s
norm=Q(0)
for u,v,a in ghost:
    tu,s=mirror(u);tv,t=mirror(v)
    for x,y,b in ghost:
        norm+=a*b*s*t*wedge_metric(tu,x)*wedge_metric(tv,y)
assert norm>0
paired=Mat([[S[i,j]/norm for j in range(14)] for i in range(29)])
# Authenticate the complete factor matrix and reconstruct EVERY one of
# its 50 literal rows in the corrected seed-major order.
K0=read_zip(16887151104,'1202/kernel.txt',
    'de9a210821f92d26817ec6c228890fea0d365a72947329301e8a12d3cf11b8ed')
ll=K0.decode().splitlines();assert ll.pop(0)=='230 29'
K=[list(map(int,l.split())) for l in ll];assert len(K)==230 and all(len(z)==29 for z in K)
f=read_zip(16899282643,'matter-seeds.txt.gz',
    '41bf757649cd7178b87d76e5ca33644ec924ffccfb538d0235564c2fd1fd58af')
rows=[];offset=0
lines=iter(gzip.decompress(f).decode().splitlines())
for l in lines:
    if l.startswith('I 1 2 0 2 '):
        assert l=='I 1 2 0 2 230 29 1';break
else:raise ValueError('missing 1202 factor block')
for j in range(53):
    s=next(lines).split();assert s[0]=='S'
    i,cp,o,d,n,r=map(int,s[1:]);assert i==j and o==offset
    offset+=cp*d
    for _ in range(n):assert next(lines).split()[0]=='C'
    for _ in range(r):
        s=next(lines).split();assert s[0]=='R'
        v=list(map(int,s[3:]));assert len(v)==d
        for copy in range(cp):
            rows.append([sum(v[h]*K[o+h*cp+copy][k] for h in range(d)) for k in range(29)])
assert offset==230 and len(rows)==50
serial='50 29\n'+'\n'.join(' '.join(map(str,r)) for r in rows)+'\n'
assert hashlib.sha256(serial.encode()).hexdigest()=='aa04a3e4531255b3f0459e7a608fc432879779454d0a14c44192c463bbc57b0a'
C=Mat(rows);out=C*paired
assert all(not out[i,j] for i in range(50) for j in range(9))
# The nine independent homogeneous directions exhaust the factor kernel.
# Every remaining old column is retained; its factor RHS is determined by
# the verified native witness, rather than an assumed particular solution.
H=Mat([[paired[i,j] for j in range(9)] for i in range(29)])
assert H.rank()==9 and C.rank()==20
family=json.loads(Path(__file__).with_name('actual-old-affine-family.json').read_text())
F=Mat([list(map(Q,v)) for v in [family['particular_for_ratio'],*family['old_homogeneous_basis']]]).transpose()
assert F.rank()==3
P=Mat([[paired[i,j] for j in range(9,14)] for i in range(29)])
PF=P*F
def serial_mat(a):
    return [[str(a[i,j]) for j in range(a.ncols())] for i in range(a.nrows())]
result={'status':'complete_1202_scalar_coordinate_bridge',
 'scope':'one complete matter type; global differentiated-scalar and composed compatibility equations remain open',
 'bridge_literal_independent_rows':A.nrows(),'additional_exact_row_checks':len(extra),
 'ghost_contravariant_norm':str(norm),
 'coordinate_basis_change':serial_mat(T),
 'all_14_native_paired_witnesses':serial_mat(paired),
 'nine_homogeneous_paired_columns':serial_mat(H),
 'five_old_particular_paired_columns':serial_mat(P),
 'actual_prescribed_three_paired_columns':serial_mat(PF),
 'factor_rhs_all_five_old_columns':serial_mat(C*P),
 'factor_rhs_prescribed_three_columns':serial_mat(C*PF),
 'factor_homogeneous_zero_checks':450,
 'native_witness_backsubstitution_checks':9813*14,
 'score_credit':0}
(root/'bridge-receipt.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if not isinstance(v,list)},indent=2))
