"""Evaluate the complete one-marked scalar action at an injective rational frame."""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations
import gzip
import json
from math import gcd, prod
from pathlib import Path

from flint import fmpq_mat, fmpz_mat
import numpy as np
from scipy.sparse import csr_matrix

from albert_scalar import historical_corners
from cubic_boundaries import CUBIC
from marked_graphs import orientations
from marked_trace import HEIGHTS, PAIRS, expansion
from trace_boundaries import HERE, NATIVE, assignment, generators, independent, necklace

LIMIT = 2**62


def magnitude(x):
    return max(abs(int(x.min())),abs(int(x.max())))


def make_corners():
    native = json.loads(gzip.decompress(NATIVE.read_bytes()))
    h = np.zeros((26,26),dtype=np.int64)
    for i,j,v in native["form"]:
        h[i,j] = int(v)
    inverse = (3*fmpq_mat(h.tolist()).inv()).tolist()
    d = np.array([list(map(int,row)) for row in inverse],dtype=np.int64)
    if not np.array_equal(h@d,3*np.eye(26,dtype=np.int64)):
        raise ArithmeticError("Invalid integral metric numerator")
    three = np.zeros((26,)*3,dtype=np.int64)
    for i,j,k,v in json.loads(CUBIC.read_bytes())["cubic"]:
        three[i,j,k] = v
    raised = three
    for axis in range(3):
        moved = np.moveaxis(raised,axis,0)
        raised = np.moveaxis((d@moved.reshape(26,-1)).reshape(moved.shape),0,axis)
    low, high = historical_corners()
    return {3:(three,raised,27),4:(low,high.transpose(0,2,1,3),81)}


def differentiated_trace(recipe):
    result = Counter()
    for (pair,word,others),c in expansion(recipe).items():
        i,j = PAIRS[pair]
        for sign,ordered in ((1,(i,j)),(-1,(j,i))):
            new,reflection = necklace(ordered+word)
            if reflection:
                result[tuple(sorted((new,)+others))] += sign*reflection*c
    return {k:v for k,v in result.items() if v}


def integer_traces(polynomials, x):
    @cache
    def half(word):
        if len(word)==1:
            return x[word[0]]
        core = half(word[:-1])
        if 26*magnitude(core)*magnitude(x[word[-1]]) >= LIMIT:
            raise ArithmeticError("Half-word product exceeds its integer bound")
        return core@x[word[-1]]

    @cache
    def trace(word):
        split = len(word)//2
        a,b = half(word[:split]),half(word[split:])
        return dot(a,b.T)

    @cache
    def monomial(words):
        return prod(trace(w) for w in words)

    result = [sum(c*monomial(k) for k,c in poly.items()) for poly in polynomials]
    half.cache_clear()
    trace.cache_clear()
    monomial.cache_clear()
    return result


def dot(a,b):
    x,y = a.ravel(), b.ravel()
    bound = magnitude(x)*magnitude(y)
    if not bound:
        return 0
    if bound >= LIMIT:
        return sum(int(i)*int(j) for i,j in zip(x,y))
    chunk = max(1, (LIMIT-1)//bound)
    return sum(int(x[j:j+chunk] @ y[j:j+chunk]) for j in range(0,len(x),chunk))


def axis_action(value, matrix, norm, arm):
    if norm*magnitude(value)>=LIMIT:
        raise ArithmeticError("Tensor-axis bound exceeded")
    moved = np.moveaxis(value,arm,0)
    answer = matrix @ moved.reshape(26,-1)
    return np.moveaxis(answer.reshape(moved.shape),0,arm)


def column(value, matrices, norms, axes, labels):
    if not axes:
        return value
    prev = {():value}
    for pos,arm in enumerate(axes):
        now = {}
        for subset in combinations(labels,pos+1):
            total = np.zeros_like(value)
            bound = 0
            for j,label in enumerate(subset):
                term = axis_action(prev[subset[:j]+subset[j+1:]], matrices[label], norms[label], arm)
                bound += magnitude(term)
                if bound>=LIMIT:
                    raise ArithmeticError("Signed column sum exceeds its integer bound")
                total += (-1)**(pos-j)*term
            now[subset] = total
        prev = now
    return prev[tuple(labels)]


def graph_columns(x, bases, records, heights=HEIGHTS):
    matrices = [csr_matrix(t) for t in x]
    norms = [int(np.max(np.abs(t).sum(axis=1))) for t in x]
    brackets = [(x[i]@x[j]-x[j]@x[i]).T for i,j in PAIRS]
    @cache
    def marked(width, join, arm, pair):
        low = bases[width][0].transpose(join)
        m = brackets[pair]
        value = axis_action(low,csr_matrix(m),int(np.max(np.abs(m).sum(axis=1))),arm)
        inds = np.flatnonzero(value.ravel())
        return inds,value.ravel()[inds]

    result = []
    for width,program,recipes in records:
        low,up,den = bases[width]
        order,axes,marks = program["order"],program["axes"],program["marked_columns"]
        prefix = up
        for col,arms in zip(order,axes):
            if col in marks:
                break
            prefix = column(prefix,matrices,norms,arms,range(heights[col]))
        vals = [0]*len(recipes)
        for pair,sign,labels in orientations(marks, heights):
            value = prefix
            for col,arms in zip(order,axes):
                if col in marks:
                    value = column(value,matrices,norms,arms,labels[col])
            flat = value.ravel()
            for k,rec in enumerate(recipes):
                inds,coeff = marked(width,tuple(rec["lower_axes"]),rec["marked_arm"],pair)
                if len(inds):
                    vals[k] += sign*dot(coeff, flat[inds])
        result.extend(vals)
    marked.cache_clear()
    return result


def group_records(records):
    groups = []
    for width,bank in records:
        for spec in bank["recipes"]:
            if not groups or (width,spec["program_id"]) != (groups[-1][0],groups[-1][1]["program_id"]):
                groups.append((width,spec,[]))
            groups[-1][2].append(spec)
    return groups


def solve(matrix, coordinates, denominators):
    a = np.array([[n*pow(den,-1,1009)%1009 for n in row]
                  for den,row in zip(denominators,matrix)],dtype=np.int64)
    pivots = independent(a,1009)
    if len(pivots)==len(coordinates):
        return {"rational_rank":len(coordinates),"independent_source_rows":pivots}
    if len(pivots)!=len(coordinates)-1:
        raise ArithmeticError(("Unexpected scalar boundary rank",len(pivots)))
    kernel, dim = fmpz_mat([matrix[j] for j in pivots]).nullspace()
    if dim!=1:
        raise ArithmeticError("Selected rational minor lost rank")
    vector = [int(kernel[i,0]) for i in range(len(coordinates))]
    common = gcd(*vector)
    vector = [v//common for v in vector]
    if next(v for v in vector if v)<0:
        vector = [-v for v in vector]
    residual = [sum(c*v for c,v in zip(row,vector)) for row in matrix]
    rank = len(pivots)+int(any(residual))
    return {"rational_rank":rank,"independent_source_rows":pivots,
            "primitive_evaluation_covector":vector,"nonzero_residuals":sum(bool(x) for x in residual)}


def run(trace, extensions, checkpoint, out):
    shape = "4331"
    record = json.loads((HERE/"actual-scalar.json").read_bytes())[shape]
    frame = [record["point_seeds"][i] for i in record["selected_points"]]
    native = generators()
    bases = make_corners()
    polys = [differentiated_trace(r) for r in trace["recipes"]]
    records = group_records([(e["width"],e) for e in extensions])
    denominators = [1]*len(polys)+[bases[width][2] for width,_,recipes in records for _ in recipes]
    from hashlib import sha256
    pin = sha256(json.dumps([trace["recipes"],[e["recipes"] for e in extensions],frame]).encode()).hexdigest()
    saved = json.loads(checkpoint.read_bytes()) if checkpoint.exists() else {"pin":pin,"columns":[]}
    if saved["pin"]!=pin:
        raise ValueError("Exact checkpoint belongs to a different source bank")
    columns = saved["columns"]
    for seed in frame[len(columns):]:
        x = assignment(seed,native)
        columns.append(integer_traces(polys,x)+graph_columns(x,bases,records))
        temp = checkpoint.with_suffix(".tmp")
        temp.write_text(json.dumps(saved,separators=(",",":")))
        temp.replace(checkpoint)
        if len(columns)%5==0:
            print(f"{len(columns)}/{len(frame)} rational points",flush=True)
    matrix = list(map(list,zip(*columns)))
    result = {"source_count":len(matrix),"point_seeds":frame,"row_denominators":denominators,
              "row_numerators":matrix,**solve(matrix,frame,denominators)}
    raw = json.dumps(result,separators=(",",":")).encode()
    out.write_bytes(gzip.compress(raw,mtime=0))
    print({k:result[k] for k in ("source_count","rational_rank")},flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trace",type=Path)
    parser.add_argument("--basis",type=Path,default=HERE/"data/source-basis.json.gz")
    parser.add_argument("--append",type=Path,action="append",default=[])
    parser.add_argument("--checkpoint",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.trace:
        traced=json.loads(args.trace.read_bytes())
        extended=[json.loads(p.read_bytes()) for p in args.append]
    else:
        basis=json.loads(gzip.decompress(args.basis.read_bytes()))["recipes"]
        traced={"recipes":[v["traces"] for v in basis if v["width"]==0]}
        extended=[{"width":width,"recipes":[v for v in basis if v["width"]==width]}
                  for width in (3,4)]
    run(traced,extended,args.checkpoint,args.out)
