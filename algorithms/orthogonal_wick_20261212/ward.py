"""Check the three native second-jet equations by explicit colour walks.

All entries are expanded before Wick averaging. The extra first jet
selected by the pair rule is replaced by the opposite matrix unit pair.
Each ordered word stands for an ordinary defining trace.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from fractions import Fraction as Q
import json
from direct import add,mul,x,y,z,u,v


def diagonal(vals,i):
    return (-1)**(i%2)*vals[i//2]


def exterior(vals,i):
    return mul((-1)**(i%2),vals[i//2])


def diff(vals,i,j):
    return add(exterior(vals,i),mul(-1,exterior(vals,j)))


roots = []
for i,j in combinations(range(3),2):
    for eps in (0,1):
        roots.extend(((2*i,2*j+eps),(2*j+eps,2*i)))
quantum = [mul(2,diff(u,i,j),diff(v,i,j)) for i,j in roots]
wick = [mul(Q(-1,diagonal(x,i)-diagonal(x,j)),q)
        for (i,j),q in zip(roots,quantum)]
basis = []
for i,j in roots:
    basis.append({i:(j,1),j^1:(i^1,-1)})


@lru_cache(None)
def weight(mask):
    return mul(*(w for r,w in enumerate(wick) if mask >> r & 1))


@lru_cache(None)
def steps(letter,i):
    if isinstance(letter,int):
        if i not in basis[letter]:
            return []
        j,c = basis[letter][i]
        return [(j,c,0,0)]
    result = [(i,diagonal(dict(X=x,Y=y,Z=z)[letter],i),0,0)]
    for r,mat in enumerate(basis):
        if i in mat:
            j,c = mat[i]
            if letter == "Y":
                result.append((j,c,1 << r,0))
            if letter == "Z":
                result.append((j,c,0,1 << (r^1)))
    return result


def trace(word):
    # Y and Z record their pair labels separately. Repetitions have
    # square-zero covariance. The root code for -r is r xor 1.
    states = {(i,i,0,0):1 for i in range(6)}
    for k,letter in enumerate(word):
        nxt = defaultdict(int)
        left = word[k+1:]
        for (start,i,a,b),amount in states.items():
            for j,c,da,db in steps(letter,i):
                if a & da or b & db:
                    continue
                l,r = a|da,b|db
                if ((l & ~r).bit_count() > left.count("Z")
                        or (r & ~l).bit_count() > left.count("Y")
                        or not weight(l|r)):
                    continue
                nxt[start,j,l,r] += c*amount
        states = nxt
    return add(*(mul(v0,weight(a)) for (i,j,a,b),v0 in states.items()
                 if i == j and a == b))


def test(split,letter,word):
    tree = add(trace(tuple(split+word)),mul(-1,trace(tuple(split[::-1]+word))))
    loop = add(*(mul(q,trace((r,)+tuple(word[:i])+(r^1,)+tuple(word[i+1:])))
               for r,q in enumerate(quantum)
               for i,c in enumerate(word) if c == letter))
    assert not add(tree,loop), (split,word,tree,loop)
    return sorted(set(k.bit_count()//2 for k in tree))


if __name__ == "__main__":
    report = {}
    for split,extra in (("YZ","X"),("ZX","Y"),("XY","Z")):
        words = ("X","XYZX","XXYZYXZ","XYZXXYZY","XXYYXZZ")
        perm = str.maketrans("XYZ",extra+split)
        verified = [test(split,extra,word.translate(perm)) for word in words]
        assert set().union(*verified) >= {1,2,3}
        report[split] = verified
    print(json.dumps(report,sort_keys=True))

