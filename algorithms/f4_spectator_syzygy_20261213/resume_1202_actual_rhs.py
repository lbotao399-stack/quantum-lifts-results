"""Replay all actual RHS rows against the old prescribed affine family."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
import zipfile,json,hashlib,sys
z=zipfile.ZipFile(sys.argv[1])
b=z.read('0/type-matter-receipt.json')
assert hashlib.sha256(b).hexdigest()=='c40944b8b3c40c1a7edb3e705d25ea6ba6cfbd0cc589f1303b17fe7d988e0331'
r=json.loads(b)
a=json.loads(Path(__file__).with_name('actual-old-affine-family.json').read_text())
assert a['old_kernel_sha256']==r['kernel_sha256']
v=[list(map(F,t)) for t in [a['particular_for_ratio'],*a['old_homogeneous_basis']]]
rows=[[sum(F(x)*y for x,y in zip(rr,t)) for t in v] for rr in r['actual_rhs']]
assert len(rows)==4814
nonzero=[sum(bool(row[j]) for row in rows) for j in range(3)]
assert nonzero==[4508,4074,4088]
piv={};idx=[]
for i,rr in enumerate(rows):
    w={j:x for j,x in enumerate(rr) if x}
    while w:
        j=min(w);t=w[j]
        if j not in piv:
            piv[j]={k:x/t for k,x in w.items()};idx.append(i);break
        for k,x in piv[j].items():
            q=w.get(k,0)-t*x
            if q:w[k]=q
            elif k in w:del w[k]
    if len(piv)==3:break
assert idx==[0,3,18]
def determinant_mod(p):
    a=[[x.numerator*pow(x.denominator,-1,p)%p for x in rows[i]] for i in idx]
    return sum((-1)**sum(s[i]>s[j] for i in range(3) for j in range(i+1,3))*a[0][s[0]]*a[1][s[1]]*a[2][s[2]] for s in permutations(range(3)))%p
primes=[1000003,1000033,1000037]
res=[determinant_mod(p) for p in primes]
assert res==[425424,714379,983980]
print(json.dumps({'literal_rows':4814,'exact_contractions':14442,'nonzero_entries_per_column':nonzero,'rank':3,'minor_rows_zero_based':idx,'primes':primes,'minor_residues':res,'score_credit':0,'scope':'actual RHS on full affine family, not membership in scalar matter image'},indent=2))
