"""Proper closed products and the full two-flavour Cartan target at fixed level."""
import argparse
from functools import cache
from itertools import combinations, permutations, product
import json
from math import comb
from pathlib import Path

import numpy as np
from flint import nmod_mat


def reflections(group):
    if group == "Sp3":
        for perm in permutations(range(3)):
            for signs in product((-1,1),repeat=3):
                yield np.eye(3,dtype=np.int64)[list(perm)]*np.array(signs)[:,None]
    elif group == "G2":
        plane = np.array([[1,0],[0,1],[-1,-1]],dtype=np.int64)
        for perm in permutations(range(3)):
            for sign in (-1,1):
                yield sign*plane[list(perm[:2])]
    else:
        raise ValueError(group)


def cartan_character(group, degree, max_b=None):
    group_matrices = list(reflections(group))
    rank = len(group_matrices[0])
    dimensions = {}
    for w in group_matrices:
        traces = [0] + [int(np.trace(np.linalg.matrix_power(w,k))) for k in range(1,degree+1)]
        symmetric, exterior = [1], [1]
        for n in range(1,degree+1):
            numerator = sum(traces[k]*symmetric[n-k] for k in range(1,n+1))
            sn, remainder = divmod(numerator,n)
            if remainder:
                raise ArithmeticError("Invalid symmetric character")
            symmetric.append(sn)
            if n <= rank:
                numerator = sum((-1)**(k-1)*traces[k]*exterior[n-k] for k in range(1,n+1))
                en, remainder = divmod(numerator,n)
                if remainder:
                    raise ArithmeticError("Invalid exterior character")
                exterior.append(en)
        for b in range((degree//2 if max_b is None else min(degree//2,max_b))+1):
            for spin in range(min(b,rank)+1):
                key = b,spin
                value = symmetric[degree-b-spin]*symmetric[b-spin]*exterior[spin]
                dimensions[key] = dimensions.get(key,0)+value
    for key,total in list(dimensions.items()):
        dimensions[key], rem = divmod(total,len(group_matrices))
        if rem:
            raise ArithmeticError("The Weyl average is nonintegral")
    return dimensions


def minor(values, prime):
    if not values.size:
        return [],[],1
    a = nmod_mat(values.tolist(),prime)
    def pivots(matrix):
        reduced,rank = matrix.rref()
        return [next(i for i in range(reduced.ncols()) if reduced[j,i]) for j in range(rank)]
    rows = pivots(a.transpose())
    columns = pivots(nmod_mat(values[rows].tolist(),prime)) if rows else []
    det = int(nmod_mat(values[np.ix_(rows,columns)].tolist(),prime).det()) if rows else 1
    if not det:
        raise ArithmeticError("A selected Cartan minor vanishes")
    return rows,columns,det


def cartan_weights(group):
    pos = np.eye(3,dtype=np.int64) if group == "Sp3" else np.array([[1,0],[0,1],[-1,-1]])
    weights = np.concatenate([pos,-pos])
    if group == "G2":
        weights = np.concatenate([weights,np.zeros((1,2),dtype=np.int64)])
    return weights


def run(group,level,prime=1000003,max_b=None):
    if level < 2 or level % 2:
        raise ValueError("Supply a positive even level")
    degree = level//2
    theoretical = cartan_character(group,degree,max_b)
    weights = cartan_weights(group)
    rank = weights.shape[1]
    points = max(theoretical.values(),default=0)+8
    seed = 2026120501
    rng = np.random.Generator(np.random.PCG64(seed))
    x,y = [(rng.integers(prime,size=(points,rank)) @ weights.T)%prime for _ in range(2)]
    def powers(x):
        seq = [np.ones_like(x)]
        for _ in range(degree):
            seq.append(seq[-1]*x%prime)
        return seq
    xs,ys = powers(x),powers(y)
    # A factor (d,t,f) is [u^t] Tr((X+uY)^(d-f) psi_3^f).
    factors = []
    values = []
    for d in range(2,degree+1,2):
        for f in (0,1):
            if d+f>degree:
                continue
            for t in range(d-f+1):
                factors.append((d,t,f))
                monomial = xs[d-f-t]*ys[t]%prime* (comb(d-f,t)%prime) %prime
                values.append((monomial@weights if f else monomial.sum(axis=1))%prime)

    @cache
    def recipes(start, left, y_degree, odd):
        if not left:
            return [()] if not y_degree and not odd else []
        result = []
        for i in range(start,len(factors)):
            d,t,f = factors[i]
            if d+f>left or t+f>y_degree or f>odd or d-t>left-y_degree:
                continue
            result.extend((i,*rest) for rest in recipes(i+f,left-d-f,y_degree-t-f,odd-f))
        return result

    def evaluation(recipe,s):
        scalar = np.ones(points,dtype=np.int64)
        odd = []
        for i in recipe:
            if factors[i][2]:
                odd.append(values[i])
            else:
                scalar = scalar*values[i]%prime
        output = []
        for axes in combinations(range(rank),s):
            wedge = np.zeros(points,dtype=np.int64)
            for order in permutations(axes):
                sign = (-1)**sum(i>j for i,j in combinations(order,2))
                v = scalar.copy()
                for column,j in zip(odd,order):
                    v = v*column[:,j]%prime
                wedge += sign*v
            output.append(wedge%prime)
        return np.stack(output,axis=1).ravel()
    blocks = []
    for (b,s),maximum in sorted(theoretical.items()):
        if not maximum:
            blocks.append(dict(b=b,spin=s,cartan_dimension=0,proper_rank=0,
                               witnesses=[],evaluation_columns=[],determinant=1))
            continue
        candidates = [recipe for recipe in recipes(0,degree,b,s) if len(recipe)>=2]
        matrix = np.asarray([evaluation(recipe,s) for recipe in candidates],dtype=np.int64)
        rows, columns, determinant = minor(matrix,prime)
        if len(rows)>maximum:
            raise ArithmeticError("Proper products exceed the complete Cartan dimension")
        blocks.append(dict(b=b,spin=s,cartan_dimension=maximum,proper_rank=len(rows),
                           witnesses=[[factors[k] for k in candidates[i]] for i in rows],
                           evaluation_columns=columns,determinant=determinant))
    return dict(group=group,level=level,prime=prime,points=points,seed=seed,blocks=blocks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group",choices=("G2","Sp3"),required=True)
    parser.add_argument("--level",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    result = run(args.group,args.level)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print([(v["b"],v["spin"],v["proper_rank"],v["cartan_dimension"])
           for v in result["blocks"] if v["cartan_dimension"]])
