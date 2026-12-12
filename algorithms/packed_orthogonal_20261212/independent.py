"""Independent end-to-end subidentity check from the unbounded adjoint theorem.
No assembly functions or runtime data of the producer are imported here.
"""
from fractions import Fraction as F
from math import factorial
import json

def audit(path,orbitfile):
    t=json.loads(path.read_bytes())
    level=t['level']
    power=level//6
    assert power>=6 and 6*power==level and power+5==t['N']
    g=t['source_definition']
    assert g['degree']==power+9 and g['degree']>t['N']
    assert g['scalar_determinant_degree']==3 and g['odd_markers']==list(range(6))
    assert g['double_ghost_tiles']==power-6
    # Scale factors are the literal trace-log coefficients of pure spectators.
    p=power
    raw_scale=F((-2)**(p-6),factorial(p-6))
    comm_scale=F(2**(p-6),factorial(p-6))
    rows=[list(map(F,r['ordered'])) for r in t['rows']]
    scores=[F(r['second_score']) for r in t['rows']]
    first=list(map(F,t['first_trace']))
    assert len(rows)==56 and len(first)==257 and all(len(r)==len(first) for r in rows)
    assert len(t['dual']['first'])==13 and len(t['dual']['scores'])==251
    assert [x[0] for x in t['dual']['edge_checks']]==[39,1362]
    assert t['terminal']['sections']==1 and len(t['terminal']['columns'])==127
    checks=0
    # The uniform proof is in the original 1,9,18 chart. This check does
    # not assume the new solver chose that minor or the same descent form.
    a,b,c=1,9,18
    assert [row[:3] for row in (rows[a],rows[b],rows[c])]==[
        [comm_scale*x for x in line] for line in ((-3,4,6*p-4),(-3,4,5*p+1),(0,-1,-1))]
    assert [scores[i] for i in (a,b,c)]==[raw_scale*x for x in
             (144*(p-5)*(p-4),192*(p-5),-48)]
    for r,score in zip(rows,scores):
        x,y,z=[u/comm_scale for u in r[:3]]
        # alpha+beta = -x/3, gamma = 4(alpha+beta)-y.
        both=-x/3;gamma=4*both-y
        beta=(z+gamma-both*(6*p-4))/(5-p)
        alpha=both-beta
        assert all(v==alpha*A+beta*B+gamma*C for v,A,B,C in zip(r,rows[a],rows[b],rows[c]))
        assert score==alpha*scores[a]+beta*scores[b]+gamma*scores[c]
        checks+=len(r)+1
    coeff=[F(15*p*(p-3),2*(p-5)),F(-15*p,p-5),F(-15*p)]
    assert all(x==(-1)**(p-6)*sum(rows[i][j]*v for i,v in zip((a,b,c),coeff))
               for j,x in enumerate(first))
    # Independent summation of every generated orbit and every restricted coordinate.
    select=t['frame']['columns']; sums=[F()]*(len(select)+1);count=0
    with orbitfile.open() as stream:
        for line in stream:
            key,value,*terms=line.split();count+=1
            data=bytes.fromhex(key);letters=[]
            while data:
                k=data[0];assert 2<=k<len(data);letters.extend(data[1:k+1]);data=data[k+1:]
            assert len(letters)==2*p+2 and letters.count(3)==letters.count(4)==p-3
            assert sum(x>=5 for x in letters)==1
            for i in range(3):assert letters.count(i)==2+letters.count(5+i)
            for term in terms:
                i,v=map(int,term.split(':'));sums[i]+=F(value)*v
    assert count==t['frame']['counts'][2] and sums[:-1]==[first[j] for j in select]
    raw=-360*(p-2)*(p*p-p-18)*raw_scale
    assert raw==F(t['raw_third'])==-sums[-1]/t['frame']['multiple']
    corr=sum(v*scores[i] for i,v in zip((a,b,c),coeff))
    assert corr==F(t['finite_third'])
    assert F(t['third_coordinate'])==(-1)**p*(raw+corr)!=0
    return dict(method='independent uniform subidentities and complete orbit contraction',orders=[1,2,3],
        dimensions=checks,first_entries=len(first),orbit_rows=count,passed=True)
