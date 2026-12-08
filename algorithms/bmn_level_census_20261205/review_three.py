"""Replay all three-flavour boundary rectangles and Cartan product minors independently."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path

import numpy as np
from modular_minors import determinant as minor_determinant

from two_flavours import PRIME, native


def weight_multiplicity(highest, weight):
    rho = (2, 1, 0)
    shifted = tuple(a+b for a,b in zip(highest,rho))
    result = 0
    for order in permutations(range(3)):
        d = [shifted[j]-w-r for j,w,r in zip(order,weight,rho)]
        if sum(d) == 0 and d[0] >= 0 and d[2] <= 0:
            sign = (-1)**sum(i>j for i,j in combinations(order,2))
            result += sign*(1+min(d[0], -d[2]))
    return result


def dimensions(repository, group, level, weight):
    table = {"G2":"g2_parity_index_j28_j30_v1.json", "Sp3":"sp3_parity_index_j30_j32_v1.json"}
    path = repository/"algorithms/bmn_rank_certificates_20261117/evidence/inputs"/table[group]
    if 2*sum(weight) != level:
        raise ValueError("Ordinary weight and level differ")
    source = next((row for row in json.loads(path.read_bytes())["levels"] if row["level"] == level), None)
    if source is None:
        from ordinary_colour import counts
        return counts(group, weight)
    result = Counter()
    for column in source["columns"]:
        multiplicity = weight_multiplicity(column["weights"],weight)
        if multiplicity < 0:
            raise ArithmeticError("Negative Weyl multiplicity")
        for block in column["sectors"]:
            result[block["sector"][0]] += multiplicity * block["dimension"]
    return [result[s] for s in range(max(s for s,v in result.items() if v)+1)]


def image(packet, row, repository, libraries):
    from fortuity.bmn.words import Q_expr, Q_multi, charges_of_content, content
    group,weight,spin = packet["group"],tuple(packet["weight"]),row["spin"]
    targets = {}
    for item in row["frames"]:
        d = item["degree"]
        if d in targets or item["points"] < 1 or not 0 <= d <= item["k"]:
            raise ValueError("Invalid exterior frame")
        frame,_ = native(repository,libraries,group,d,item["points"],item["k"],row["seed"]+71*d)
        targets[d] = frame
    indices = row["evaluation_columns"]
    selected = row["witnesses"]
    if len(set(indices)) != len(selected) or len(indices) != len(selected):
        raise ValueError("The boundary minor is not square")
    digest = sha256()
    square = np.empty((len(selected),len(indices)),dtype=np.uint32)
    for start in range(0,len(selected),32):
        sources = [tuple(tuple(trace) for trace in w) for w in selected[start:start+32]]
        variations = [Q_multi(w) for w in sources]
        if any(charges_of_content(content(w))!=(spin,*weight) for w in sources) or any(Q_expr(v) for v in variations):
            raise ArithmeticError("Wrong native degree or nonzero second variation")
        parts = []
        for degree,frame in targets.items():
            words = sorted({w for v in variations for w in v if sum(content(w)[3:6]) == degree})
            values = frame.eval_words(words,dtype=np.int64) if words else ()
            positions = {w:i for i,w in enumerate(words)}
            part = np.zeros((len(sources),frame.ncols),dtype=np.int64)
            for i,variation in enumerate(variations):
                for w,c in variation.items():
                    if w in positions:
                        part[i] += c * values[positions[w]]
            parts.append(part % PRIME)
        values = np.concatenate(parts,axis=1).astype("<u4")
        digest.update(values.tobytes())
        square[start:start+len(sources)] = values[:,indices]
    determinant = minor_determinant(square,PRIME)
    if digest.hexdigest()!=row["full_evaluation_sha256"] or determinant!=row["determinant"] or not determinant:
        raise ArithmeticError("The literal trace differential disagrees with the native minor")
    return len(selected),len(selected)*sum(f.ncols for f in targets.values())


def products(group, weight, row):
    from fortuity.bmn.words import Q_expr, expr_sector, u_gen, v_gen, w_gen

    rank = 2 if group=="G2" else 3
    spin,points = row["spin"],row["points"]
    rng = np.random.Generator(np.random.PCG64(row["seed"]))
    def diagonal(v):
        if rank == 2:
            v = np.column_stack((v,-v.sum(axis=1)))
        result = np.column_stack((v,-v))
        if rank == 2:
            result = np.column_stack((result,np.zeros(len(result),dtype=np.int64)))
        return result % PRIME
    even = {n: diagonal(rng.integers(PRIME,size=(points,rank))) for n in (0,1,2,6)}
    cartan = diagonal(np.eye(rank,dtype=np.int64))

    @lru_cache(None)
    def factor(name):
        family,n,idx,*tail = name
        if len(idx)!=n-(family!="u") or n not in (2,4,6):
            raise ValueError("Incorrect graviton index list")
        if family == "u":
            expr = u_gen(idx)
        elif family == "v":
            expr = v_gen(idx,tail[0])
        elif family == "w":
            expr = w_gen(idx,1)
        else:
            raise ValueError(family)
        if not expr or Q_expr(expr):
            raise ArithmeticError("A graviton factor fails universal closure")
        return expr,expr_sector(expr)

    @lru_cache(maxsize=16384)
    def trace_component(trace, axes):
        odd = tuple(l for l in trace if 3<=l<=5)
        if len(axes)!=len(odd) or len(set(odd))!=len(odd):
            return 0
        coefficient = np.zeros(cartan.shape[1],dtype=np.int64)
        for order in permutations(axes):
            if any(l-3 != a//rank for l,a in zip(odd,order)):
                continue
            sign = (-1)**sum(a>b for a,b in combinations(order,2))
            v = np.ones(cartan.shape[1],dtype=np.int64)
            for axis in order:
                v = (v*cartan[axis%rank])%PRIME
            coefficient += sign*v
        if not np.any(coefficient):
            return 0
        v = coefficient[None,:] % PRIME
        for letter in trace:
            if letter in even:
                v = v*even[letter]%PRIME
        return v.sum(axis=1)%PRIME

    @lru_cache(maxsize=16384)
    def component(word, axes):
        if len(word)==1:
            total = 0
            for multi,c in factor(word[0])[0].items():
                total = (total+(c%PRIME)*trace_component(multi[0],axes))%PRIME
            return total
        result = 0
        degree = {"u":0,"v":1,"w":2}[word[-1][0]]
        for last_degree in ((0,2) if degree==2 else (degree,)):
            for right in combinations(axes,last_degree):
                left = tuple(i for i in axes if i not in right)
                sign = (-1)**sum(i>j for i in left for j in right)
                result = (result + sign * component(word[:-1],left) * component(word[-1:],right)) % PRIME
        return result

    words,indices = row["witnesses"],row["evaluation_columns"]
    width = len(row["masks"])*points
    if (len(set(indices))!=len(words) or len(indices)!=len(words)
            or any(i<0 or i>=width for i in indices)):
        raise ValueError("Invalid product minor")
    columns = defaultdict(list)
    for i,value in enumerate(indices):
        mask_index,point = divmod(value,points)
        mask = row["masks"][mask_index]
        if not 0<=mask<(1<<(3*rank)):
            raise ValueError("Invalid Cartan exterior coordinate")
        axes = tuple(i for i in range(3*rank) if mask & (1<<i))
        columns[axes].append((i,point))
    square = np.empty((len(words),len(words)),dtype=np.int64)
    for i,raw in enumerate(words):
        word = tuple((family,n,tuple(idx),*tail) for family,n,idx,*tail in raw)
        degree = tuple(map(sum,zip(*(factor(name)[1] for name in word))))
        if len(word)<2 or degree!=(spin,*weight):
            raise ValueError("Product has the wrong charge or is not proper")
        for axes,positions in columns.items():
            value = component(word,axes)
            for k,point in positions:
                square[i,k] = int(value if np.isscalar(value) else value[point])
    determinant = minor_determinant(square,PRIME) if words else 1
    if determinant!=row["determinant"] or not determinant:
        raise ArithmeticError("The independently expanded Cartan product minor disagrees")
    return len(words)


def review(packet, repository, libraries):
    group,level,weight = packet["group"],packet["level"],packet["weight"]
    if packet["prime"]!=PRIME or 2*sum(weight)!=level or sorted(weight,reverse=True)!=weight or min(weight)<0:
        raise ValueError("Inconsistent three-flavour charge or prime")
    native(repository,libraries,group,0,1,0,0)
    dim = dimensions(repository,group,level,weight)
    if packet["dimensions"]!=dim or len(packet["products"])!=len(dim) or len(packet["images"])!=max(len(dim)-1,0):
        raise ArithmeticError("The independent character inventory differs")
    if any(r["spin"]!=s for s,r in enumerate(packet["products"])):
        raise ValueError("The product sectors are unordered or missing")
    lower = [products(group,weight,row) for row in packet["products"]]
    ranks,entries = [0],0
    for spin,row in enumerate(packet["images"],1):
        if row is None:
            ranks.append(0)
            continue
        if row["spin"]!=spin:
            raise ValueError("Wrong adjacent differential")
        r,n = image(packet,row,repository,libraries)
        ranks.append(r)
        entries += n
    upper = [n-out-inc for n,out,inc in zip(dim,ranks,ranks[1:]+[0])]
    if lower!=packet["proper_lower"] or upper!=packet["cohomology_upper"] or any(l>u for l,u in zip(lower,upper)):
        raise ArithmeticError("The independently computed bounds disagree")
    if packet["complete"] != (lower==upper):
        raise ArithmeticError("The completeness claim differs")
    return dict(group=group,weight=weight,dimensions=dim,boundary_ranks=ranks,verified_entries=entries,
                proper_lower=lower,cohomology_upper=upper,complete=lower==upper)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("packets",nargs="+",type=Path)
    args = parser.parse_args()
    results = []
    for path in args.packets:
        row = review(json.loads(path.read_bytes()),args.repository.resolve(),args.libraries.resolve())
        results.append(row)
        print(row["group"],row["weight"],row["verified_entries"],row["complete"],flush=True)
    args.out.write_text(json.dumps(results,indent=2)+"\n")
