"""Independent exact Fraction adjugate check of all multi-copy ghost inverse data."""
import json
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).parent
A=json.loads((D/'full-ghost-weight-transport-receipt.json').read_text())
R=json.loads((D/'ghost-gram-inverse-receipt.json').read_text())
def det(M):
    if not M:return F(1)
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]]) for j,x in enumerate(M[0]))
def mul(A,B):
    return [[sum(x*B[k][j] for k,x in enumerate(row)) for j in range(len(B[0]))] for row in A]
assert len(A['records'])==len(R['records'])==8
checks=0
for a,r in zip(A['records'],R['records']):
    assert a['label']==r['label']
    G=[list(map(F,row)) for row in a['complete_gram']]
    n=len(G);assert n==r['columns']
    H=[list(map(F,row)) for row in r['inverse']]
    d=det(G);assert d==F(r['determinant'])==F(a['leading_minor_determinants'][-1])
    C=[[(-1)**(i+j)*det([row[:i]+row[i+1:] for k,row in enumerate(G) if k!=j])/d for j in range(n)] for i in range(n)]
    assert C==H
    I=[[F(i==j) for j in range(n)] for i in range(n)]
    assert mul(G,H)==I==mul(H,G)
    checks+=3*n*n
assert checks==R['exact_entrywise_checks']
print('FULL_GHOST_GRAM_INVERSES',len(R['records']),checks)
