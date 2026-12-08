"""Complete odd-degree two-impurity cohomology from colour characters and native minors."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import comb, prod
from pathlib import Path

from flint import fmpq_mat, nmod_mat
from two_impurity_timing import StageTimes

PRIME = 1000003
LEVELS = (18, 22, 26, 30)


def field_samples(seed):
    while True:
        seed=48271*seed % 2147483647
        yield seed % PRIME


def root_data(group):
    if group == "G2":
        return [(1,0),(0,1),(1,1),(1,2),(1,3),(2,3)], (2,6)
    if group == "Sp3":
        return [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1),
                (0,2,1),(1,2,1),(2,2,1)], (2,4,6)
    raise ValueError(group)


def marked_character(group, even, odd):
    positive, degrees = root_data(group)
    zero = (0,)*len(degrees)
    adjoint = [zero]*len(degrees) + positive + [tuple(-x for x in a) for a in positive]
    weights = Counter()
    for symmetric in combinations_with_replacement(range(len(adjoint)),even):
        for alternating in combinations(range(len(adjoint)),odd):
            w = tuple(sum(adjoint[i][j] for i in symmetric+alternating) for j in range(len(degrees)))
            if all(x <= 0 for x in w):
                weights[tuple(-x for x in w)] += 1
    return weights


@lru_cache(None)
def cochain_series(group, even, odd, last):
    positive, degrees = root_data(group)
    weights = marked_character(group,even,odd)
    bounds = tuple(max(w[j] for w in weights) for j in range(len(degrees)))
    zero = (0,)*len(degrees)
    coeff = {(zero,0): 1}
    for root in positive:
        following = Counter(coeff)
        for (w,t),value in coeff.items():
            limit = min((b-x)//a for b,x,a in zip(bounds,w,root) if a)
            for k in range(1,limit+1):
                v = tuple(x+k*a for x,a in zip(w,root))
                following[v,t+k] += value
                following[v,t+k-1] -= value
        coeff = {key:v for key,v in following.items() if v}
    series = [sum(n*coeff.get((w,t),0) for w,n in weights.items()) for t in range(last+1)]
    for d in degrees:
        for t in range(d,last+1):
            series[t] += series[t-d]
    return series


def colour_basis(group):
    if group == "Sp3":
        out = [[(i,j,1),(j+3,i+3,-1)] for i,j in product(range(3),repeat=2)]
        for i,j in combinations_with_replacement(range(3),2):
            for a,b in ((0,3),(3,0)):
                out.append([(i+a,j+b,1)]+([(j+a,i+b,1)] if i!=j else []))
        return 6,out
    phi = Counter()
    for triple,coefficient in (((0,1,2),1),((0,3,4),1),((0,5,6),1),((1,3,5),1),
                               ((1,4,6),-1),((2,3,6),-1),((2,4,5),-1)):
        for order in permutations(range(3)):
            phi[tuple(triple[i] for i in order)] = coefficient*(-1)**sum(i>j for i,j in combinations(order,2))
    pairs=list(combinations(range(7),2))
    equations=[]
    for indices in combinations(range(7),3):
        row=[]
        for a,b in pairs:
            total=0
            for j,k in enumerate(indices):
                if k in (a,b):
                    replacement=b if k==a else a
                    total+=(1 if k==b else -1)*phi[indices[:j]+(replacement,)+indices[j+1:]]
            row.append(total)
        equations.append(row)
    reduced,rank=fmpq_mat(equations).rref()
    pivots=[next(i for i in range(21) if reduced[j,i]) for j in range(rank)]
    basis=[]
    for free in sorted(set(range(21))-set(pivots)):
        vector=[(free,1)]+[(i,-reduced[j,free]) for j,i in enumerate(pivots) if reduced[j,free]]
        entries=[]
        for pos,c in vector:
            if c!=int(c): raise ArithmeticError("Nonintegral colour frame")
            i,j=pairs[pos]
            entries.extend(((i,j,int(c)),(j,i,-int(c))))
        basis.append(entries)
    if len(basis)!=14: raise ArithmeticError("Wrong stabilizer dimension")
    return 7,basis


def trace(matrix):
    return sum(int(matrix[i,i]) for i in range(matrix.nrows())) % PRIME


def sample_frame(size,basis,seed,points,power):
    rng=field_samples(seed)
    def field():
        values=[0]*(size*size)
        for vector in basis:
            c=next(rng)
            for i,j,x in vector:
                values[i*size+j]+=x*c
        return nmod_mat(size,size,[x%PRIME for x in values],PRIME)
    out=[]
    for _ in range(points):
        x,y,psi=field(),field(),field()
        commutator=x*y-y*x
        powers=[x**0,x]
        for _ in range(2,power+1):
            powers.append(powers[-1]*x)
        traces=[trace(m) for m in powers]
        out.append((powers,traces,commutator,psi))
    return out


def partitions(total,minimum=2):
    if total==0:
        yield ()
    for d in range(minimum,total+1,2):
        for rest in partitions(total-d,d):
            yield (d,*rest)


def row_basis(matrix,prime=PRIME):
    if not matrix: return [],[],1
    full=nmod_mat(matrix,prime)
    def leading(a):
        reduced,rank=a.rref()
        return [next(i for i in range(reduced.ncols()) if reduced[j,i]) for j in range(rank)]
    rows=leading(full.transpose())
    cols=leading(nmod_mat([matrix[i] for i in rows],prime)) if rows else []
    det=int(nmod_mat([[matrix[i][j] for j in cols] for i in rows],prime).det()) if rows else 1
    if not det: raise ArithmeticError("Singular witness minor")
    return rows,cols,det


def boundaries(degree,expected,frames):
    choices=[]
    for a in range(degree-3):
        for b in range(a+1,degree-3-a):
            for scalars in partitions(degree-4-a-b):
                choices.append((a,b,scalars))
    matrix=[[] for _ in choices]
    for powers,traces,commutator,psi in frames[:expected+5]:
        @lru_cache(None)
        def marked(a,b):
            return trace(commutator*powers[a]*psi*powers[b])
        for i,(a,b,scalars) in enumerate(choices):
            v=(marked(a,b)-marked(b,a))*prod(traces[j] for j in scalars)
            matrix[i].append(v%PRIME)
    rows,cols,det=row_basis(matrix)
    if len(rows)!=expected: raise ArithmeticError(("Source rank",degree,len(rows),expected))
    literal=[]
    for i in rows:
        a,b,scalars=choices[i]
        values=[]
        for j in cols:
            powers,traces,commutator,psi=frames[j]
            first=commutator*powers[a]*psi*powers[b]
            second=psi*powers[a]*commutator*powers[b]
            value=trace(first-second)*prod(traces[k] for k in scalars)
            values.append(value%PRIME)
        literal.append(values)
    if rows and int(nmod_mat(literal,PRIME).det())!=det:
        raise ArithmeticError("The literal native variation differs from cyclic evaluation")
    return dict(rank=len(rows),sources=[choices[i] for i in rows],columns=cols,determinant=det)


def cartan_points(group,seed,count):
    rank=len(root_data(group)[1])
    rng=field_samples(seed)
    weights=[tuple(int(i==j) for j in range(rank)) for i in range(rank)]
    if group=="G2": weights.append((-1,-1))
    weights += [tuple(-x for x in w) for w in weights]
    if group=="G2": weights.append((0,0))
    points=[]
    for _ in range(count):
        x,y=([next(rng) for _ in range(rank)] for _ in range(2))
        points.append([(sum(i*j for i,j in zip(w,x))%PRIME,
                        sum(i*j for i,j in zip(w,y))%PRIME,w) for w in weights])
    return points


def proper(degree,b,expected,points,rank):
    choices=[]
    for d in range(2,degree,2):
        for t in range(b):
            odd=(d,t,1)
            for scalars in partitions(degree-1-d):
                for marked in combinations(range(len(scalars)),b-1-t):
                    factors=tuple(sorted((v,int(j in marked),0) for j,v in enumerate(scalars)))+(odd,)
                    if len(factors)>=2: choices.append(factors)
    choices=sorted(set(choices))
    matrix=[[] for _ in choices]
    for point in points[:expected//rank+5]:
        @lru_cache(None)
        def value(factor):
            d,t,f=factor
            values=[comb(d-f,t)*pow(x,d-f-t,PRIME)*pow(y,t,PRIME)%PRIME for x,y,w in point]
            if f:
                return tuple(sum(c*entry[2][j] for c,entry in zip(values,point))%PRIME for j in range(rank))
            return sum(values)%PRIME
        for i,r in enumerate(choices):
            scalar=prod(value(k) for k in r[:-1])%PRIME
            matrix[i].extend(scalar*c%PRIME for c in value(r[-1]))
    rows,cols,det=row_basis(matrix)
    if len(rows)!=expected: raise ArithmeticError(("Product rank",degree,b,len(rows),expected))
    # Compute each selected coefficient by literal multiplication of X+uY
    # on a single colour line, differentiating the product once if t=1.
    literal=[]
    for i in rows:
        values=[]
        for col in cols:
            point,axis=divmod(col,rank)
            ev=1
            for d,t,f in choices[i]:
                total=0
                for x,y,w in points[point]:
                    constant,linear=1,0
                    for _ in range(d-f):
                        linear,constant=(linear*x+constant*y)%PRIME,constant*x%PRIME
                    total+=(linear if t else constant)*(w[axis] if f else 1)
                ev=ev*total%PRIME
            values.append(ev)
        literal.append(values)
    if rows and int(nmod_mat(literal,PRIME).det())!=det:
        raise ArithmeticError("The independently expanded product minor differs")
    return dict(rank=len(rows),witnesses=[choices[i] for i in rows],columns=cols,determinant=det)


def calculate(group,stages):
    rank=len(root_data(group)[1])
    records=[]
    for level in LEVELS:
        degree=level//2
        for b in range(3):
            with stages.measure("characters"):
                dims=[cochain_series(group,b-s,s,max(LEVELS)//2)[degree-b-s] for s in range(b+1)]
            if dims[0]!=0: raise ArithmeticError("Unexpected scalar cochains")
            outgoing=[0]*(b+1)
            if b==2: outgoing[2]=dims[2]
            h=[d-r-i for d,r,i in zip(dims,outgoing,outgoing[1:]+[0])]
            records.append(dict(level=level,b=b,cochains=dims,outgoing=outgoing,cohomology=h))
    native_seed=791103
    cartan_seed=308111
    with stages.measure("input_frames"):
        size,basis=colour_basis(group)
        frames=sample_frame(size,basis,native_seed,max(r["outgoing"][-1] for r in records)+5,max(LEVELS)//2)
        points=cartan_points(group,cartan_seed,max(max(r["cohomology"]) for r in records)//rank+5)
    certs=[]
    previous={}
    for r in records:
        degree,b=r["level"]//2,r["b"]
        h=r["cohomology"]
        certificate={}
        if b:
            with stages.measure("products_and_checks"):
                certificate["products"]=proper(degree,b,h[1],points,rank)
        if b==2:
            with stages.measure("boundaries_and_checks"):
                certificate["boundary"]=boundaries(degree,r["outgoing"][2],frames)
        r["proper"]=h.copy()
        r["fortuitous"]=[0]*len(h)
        r["highest"]=[v-previous.get((r["level"],s),0) for s,v in enumerate(h)]
        previous.update({(r["level"],s):v for s,v in enumerate(h)})
        certs.append(certificate)
    return dict(group=group,rows=records),dict(native_seed=native_seed,cartan_seed=cartan_seed,
                                               prime=PRIME,certificates=certs)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    stages=StageTimes()
    answer,certificates=calculate(args.group,stages)
    with stages.measure("serialization"):
        args.out.mkdir(parents=True,exist_ok=False)
        for name,data in (("answer",answer),("certificate",certificates)):
            (args.out/(name+".json")).write_text(json.dumps(data,separators=(",",":"))+"\n")
    stages.save(args.out)
