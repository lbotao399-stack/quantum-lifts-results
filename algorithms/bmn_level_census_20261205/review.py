"""Check full noncommuting evaluation rectangles and proper-product witnesses independently."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from two_flavours import PRIME, native


def proper_products(packet):
    group = packet["group"]
    rank = 3 if group == "Sp3" else 2
    rng = np.random.Generator(np.random.PCG64(packet["seed"]))
    def eigenvalues(coordinates):
        if rank == 2:
            coordinates = np.column_stack([coordinates,-coordinates.sum(axis=1)])
        values = np.column_stack([coordinates,-coordinates])
        if rank == 2:
            values = np.column_stack([values,np.zeros(len(values),dtype=np.int64)])
        return values % PRIME
    X,Y = [eigenvalues(rng.integers(PRIME,size=(packet["points"],rank))) for _ in range(2)]
    H = eigenvalues(np.eye(rank,dtype=np.int64))

    @cache
    def factor(d,t,f):
        # Multiply the two-term polynomials for each diagonal entry literally.
        poly = [np.ones_like(X)]
        for _ in range(d-f):
            v = [np.zeros_like(X) for _ in range(len(poly)+1)]
            for i,c in enumerate(poly):
                v[i] += X*c
                v[i+1] += Y*c
            poly = [z%PRIME for z in v]
        return (poly[t]@H.T if f else poly[t].sum(axis=1))%PRIME

    result = {}
    for block in packet["blocks"]:
        b,s = block["b"],block["spin"]
        words,cols = block["witnesses"],block["evaluation_columns"]
        axes = list(combinations(range(rank),s))
        matrix = []
        for w in words:
            if (len(w)<2 or any(d%2 or not 0<=t<=d-f or f not in (0,1) for d,t,f in w)
                    or (sum(d+f for d,t,f in w),sum(t+f for d,t,f in w),sum(f for d,t,f in w))
                    != (packet["level"]//2,b,s)):
                raise ValueError("The witness is not a proper product with the requested charges")
            row = []
            for col in cols:
                i,j=divmod(col,len(axes))
                scalar,odd = 1,[]
                for d,t,f in w:
                    v = factor(d,t,f)[i]
                    if f:
                        odd.append([int(v[k]) for k in axes[j]])
                    else:
                        scalar = scalar*int(v)%PRIME
                row.append(scalar*(int(nmod_mat(odd,PRIME).det()) if odd else 1)%PRIME)
            matrix.append(row)
        determinant = int(nmod_mat(matrix,PRIME).det()) if words else 1
        if (len(set(cols))!=len(words) or len(words)!=block["proper_rank"]
                or determinant!=block["determinant"] or not determinant):
            raise ArithmeticError("A proper-product Cartan minor differs")
        result[b,s] = len(words)
    return result


def check_image(row,repository,libraries,group,level,b,s,compiled=False):
    from fortuity.bmn.words import Q_multi, Q_expr, content, charges_of_content
    frame,_ = native(repository,libraries,group,s-1,row["points"],row["exterior_generators"],row["seed"])
    selected,columns = row["witnesses"],row["evaluation_columns"]
    digest = sha256()
    square = []
    for start in range(0,len(selected),64):
        exprs = []
        for raw in selected[start:start+64]:
            w = tuple(tuple(trace) for trace in raw)
            if charges_of_content(content(w))!=(s,level//2-b,b,0):
                raise ArithmeticError("A boundary source has the wrong weight")
            expr = Q_multi(w)
            if Q_expr(expr):
                raise ArithmeticError("The symbolic differential fails to square to zero")
            exprs.append(expr)
        words = sorted({w for e in exprs for w in e})
        ix = {w:i for i,w in enumerate(words)}
        # NumPy exterior products and literal commutators are independent of the
        # C++ derivative evaluator. Accumulate with signed integer coefficients.
        if compiled:
            from review_compressed import literal_trace_evaluator
            evaluated = literal_trace_evaluator(frame,group,libraries)(words)
            if words and not np.array_equal(evaluated[0],frame.eval_words(words[:1],dtype=np.int64)[0]):
                raise ArithmeticError("The two literal trace backends differ")
        else:
            evaluated = frame.eval_words(words,dtype=np.int64)
        for e in exprs:
            v = np.zeros(frame.ncols,dtype=np.int64)
            for w,c in e.items():
                v += int(c)*evaluated[ix[w]]
            v %= PRIME
            digest.update(v.astype("<u4").tobytes())
            square.append(v[columns].tolist())
    det = int(nmod_mat(square,PRIME).det()) if square else 1
    if (len(selected)!=row["rank"] or len(set(columns))!=len(selected)
            or det!=row["determinant"] or not det or digest.hexdigest()!=row["full_evaluation_sha256"]):
        raise ArithmeticError("The independent differential differs in the reported evaluation frame")
    return len(selected),len(selected)*frame.ncols


def run(group,repository,libraries,chars,cartan,folder):
    # The archive uses a different character algorithm and includes cancellations
    # resolved by fermion number. Match every individual coefficient.
    old = repository/"algorithms/bmn_rank_certificates_20261117/evidence/inputs"
    names = {"G2":"g2_parity_index_j28_j30_v1.json","Sp3":"sp3_parity_index_j30_j32_v1.json"}
    level = chars["level"]
    if chars["group"]!=group or cartan["group"]!=group or cartan["level"]!=level:
        raise ValueError("Incompatible character and product packets")
    reference = next(v for v in json.loads((old/names[group]).read_bytes())["levels"] if v["level"]==level)
    blocks = {(tuple(c["weights"]),x["sector"][0]):x for c in reference["columns"] for x in c["sectors"]}
    fresh = {(tuple(c["weight"]),x["spin"]):x for c in chars["columns"] for x in c["blocks"]}
    if set(blocks)!=set(fresh) or any((x["by_fermions"],x["dimension"]) !=
             (fresh[key]["by_fermions"],fresh[key]["dimension"]) for key,x in blocks.items()):
        raise ArithmeticError("The two character calculations disagree")
    products = proper_products(cartan)
    # Load the independent Python trace algebra even for columns with no image.
    native(repository,libraries,group,0,1,0,0)
    total = checked = 0
    highest = []
    previous = Counter()
    for b in range(level//4+1):
        record = json.loads((folder/f"b{b}.json").read_bytes())
        if (record["b"],record["group"],record["level"])!=(b,group,level):
            raise ValueError("Unexpected two-flavour column")
        dim = [sum(blocks[(level//2-j,j,0),s]["dimension"] for j in range(b+1)) for s in range(b+1)]
        ranks = [0]*(b+2)
        for s in range(1,b+1):
            path = folder/f"b{b}-s{s}.json"
            if path.exists():
                row = json.loads(path.read_bytes())
                if (row["spin"],row["b"],row["group"],row["level"])!=(s,b,group,level):
                    raise ValueError("Unexpected boundary packet")
                ranks[s],entries = check_image(row,repository,libraries,group,level,b,s)
                total += entries
                checked += ranks[s]
        h = [d-ranks[s]-ranks[s+1] for s,d in enumerate(dim)]
        lower = [products.get((b,s),0) for s in range(b+1)]
        if (dim!=record["dimensions"] or h!=lower or lower!=record["proper_product_lower"]
                or ranks[:-1]!=record["boundary_rank_lower"] or h!=record["cohomology_upper"]):
            raise ArithmeticError("A native block does not saturate the rational rank identity")
        highest.append(dict(weight=[level//2-b,b,0],cohomology=[n-previous[s] for s,n in enumerate(h)]))
        previous = Counter(dict(enumerate(h)))
        print(group,b,checked,total,flush=True)
    return dict(group=group,level=level,all_highest_weight_spins=len(blocks),
                nonempty_highest_weight_spins=sum(v["dimension"]>0 for v in fresh.values()),
                total_highest_weight_cochains=sum(v["dimension"] for v in fresh.values()),
                tested_boundary_witnesses=checked,tested_boundary_entries=total,
                highest_weight_results=highest)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","characters","cartan","boundaries","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--group",choices=("G2","Sp3"),required=True)
    a=parser.parse_args()
    result=run(a.group,a.repository.resolve(),a.libraries.resolve(),json.loads(a.characters.read_bytes()),
               json.loads(a.cartan.read_bytes()),a.boundaries)
    a.out.write_text(json.dumps(result,indent=2)+"\n")
