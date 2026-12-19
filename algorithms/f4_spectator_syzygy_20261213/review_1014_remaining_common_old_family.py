"""Reproduce exact common old-family test for all three 1014 columns, 0015/0 and all three 0024 columns."""
import json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, permutations
from hashlib import sha1
root=Path(__file__).parent
def load(name, blob=None):
    raw=(root/name).read_bytes()
    if blob: assert sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==blob
    return json.loads(raw)
a=load('1014-0-block-rank-accepted-receipt.json')
z=load('0015-0-block-rank-accepted-receipt.json',a['prior_0015_receipt_blob'])
b=load('0024-three-affine-accepted-receipt.json',a['prior_0024_receipt_blob'])
f=load('actual-old-affine-family.json',a['old_family_blob'])
new=load('1014-remaining-block-rank-accepted-receipt.json')
assert [x['column'] for x in new['columns']]==[1,2]
assert all((x['rank'],x['left_rank'],x['old_rank'],x['exact_residual_checks'])==(235855,235853,3,17853150) for x in new['columns'])
groups=[r['record']['constraints'] for r in b['reviews']]+[z['constraints'],a['constraints']]+[x['constraints'] for x in new['columns']]
vectors=[list(map(F,v)) for v in [f['particular_for_ratio'],*f['old_homogeneous_basis']]]
def canonical(g):
    x,y=map(lambda r:list(map(F,r)),g)
    assert x[0]==1 and y[0]==0 and y[1]==1
    return [[u-x[1]*v for u,v in zip(x,y)],y]
c=canonical(groups[0])
count=0
for g in groups:
    for row,ref in zip(canonical(g),c):
        for x,y in zip(row,ref):
            assert x==y
            count+=1
assert count==new['common_annihilator_entry_checks']==70
dots=[[sum(F(x)*y for x,y in zip(row,v)) for v in vectors] for g in groups for row in g]
assert all(x==0 for row in dots for x in row)
assert len(dots)*3==new['old_family_direct_dot_checks']==42
assert len(dots)==14
nonzero=[]
for cols in combinations(range(5),3):
    d=F(0)
    for q in permutations(range(3)):
        sign=(-1)**sum(q[i]>q[j] for i in range(3) for j in range(i+1,3))
        d+=sign*vectors[0][cols[q[0]]]*vectors[1][cols[q[1]]]*vectors[2][cols[q[2]]]
    if d:nonzero.append(list(cols))
assert nonzero==z['nonzero_family_minor_indices'] and len(nonzero)==10
print('PASS: 70 exact annihilator entries, 42 direct products, ten nonzero minors; common old family dimension 3.')
