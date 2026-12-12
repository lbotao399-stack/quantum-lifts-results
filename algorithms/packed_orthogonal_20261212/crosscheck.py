"""Additional development comparison with the full historical symbolic Pfaffian."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import lower

def verify(src,path):
    lower.attach(src)
    import mixed_incoming as m
    from orthogonal_glueball_first_pair import GHOSTS,PHI
    from so11_algebra import natural_leading_terms
    from orthogonal_glueball_third_pair import encode
    from so11_pfaffian import source_relation
    alphabet=PHI+GHOSTS+tuple((0,0,tuple(j for j in range(3) if j!=i)) for i in range(3))
    relation=source_relation()
    n=0
    with path.open() as stream:
        for line in stream:
            h,v,*wt=line.split()
            b=bytes.fromhex(h);tr=[]
            while b:
                tr.append(tuple(alphabet[j] for j in b[1:1+b[0]]));b=b[b[0]+1:]
            s,w=m.so_canon(tuple(tr))
            actual=s*sum(c*relation.coefficient(encode(u)) for u,c in natural_leading_terms(w).items())
            assert actual==F(v),(n,v,actual)
            if n%50==0:relation.clear()
            n+=1
    print(n,'natural primitive coefficients independently reproduced')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('sources',type=Path)
    ap.add_argument('orbits',type=Path)
    a=ap.parse_args()
    verify(a.sources,a.orbits)
