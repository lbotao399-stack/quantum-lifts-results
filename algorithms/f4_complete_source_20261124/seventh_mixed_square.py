"""Solve complete colour blocks of the seventh-power mixed-ghost Ward equation."""
import argparse
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from math import gcd, lcm
from pathlib import Path
import sys

from flint import fmpq, fmpz_mat

from seventh_minimal_scalar import CARTAN_POWERS, MinimalPower, integer_kernel, isolated_casimir
from seventh_spectators import native_paths


def run(repository, scalar, minimal=None, compact_certificate=False, weight=None, seeds_only=False):
    page = native_paths(repository)
    sys.path.insert(0, str(page.parent / "eight_albert_review"))
    from colour import Colour, add, apply, compact, items, wedge
    from first_page_tower import Harmonics, Mixed
    from intermediate_rank import exchange_trace, tensor_multiplicity

    colour = Colour()
    harmonics = Harmonics(colour)
    power = None
    if scalar in CARTAN_POWERS:
        degree = CARTAN_POWERS[scalar]
        power = MinimalPower(minimal or repository/"algorithms/f4_resume_20261204/native26.json.gz",colour,degree)
    else:
        by_weight = defaultdict(list)
        for i,j in combinations_with_replacement(range(52),2):
            by_weight[tuple(x+y for x,y in zip(colour.weights[i],colour.weights[j]))].append((i,j))

    @lru_cache(32768)
    def act(root, pair):
        if power is not None:
            return power.act(root,pair)
        if scalar == "harmonic-three":
            return colour.act(root,pair)
        i, j = pair
        out = {}
        for k, x in colour.br[root][i].items():
            add(out, tuple(sorted((k,j))), x)
        for k, x in colour.br[root][j].items():
            add(out, tuple(sorted((i,k))), x)
        return compact(out)

    def reverse(pair):
        if power is not None:
            return power.reverse(pair)
        if scalar == "harmonic-three":
            transformed = [harmonics.mirror[k] for k in items(pair)]
            dest,sign = wedge([i for i,_ in transformed])
            for _,x in transformed:
                sign *= x
            return dest,sign
        (i,x),(j,y) = [harmonics.mirror[k] for k in pair]
        return tuple(sorted((i,j))), x*y

    def seeds(i, j, eigenvalue):
        if scalar == "harmonic-three":
            return harmonics.seed_basis(5,i,j)
        left = colour.weight(harmonics.high[5][i])
        right = colour.weight(harmonics.high[5][j])
        weight = tuple(a-b for a,b in zip(left,right))
        slots = power.words(weight) if power is not None else by_weight[weight]
        equations = defaultdict(dict)
        for column,pair in enumerate(slots):
            vector = power.shifted(pair,eigenvalue) if power is not None else colour.shifted({pair:1},eigenvalue)
            for dest,x in vector.items():
                equations["Casimir",dest][column] = x
            for tag, roots, powers in (("raise",colour.data["raising"],harmonics.labels[5,j]),
                                      ("lower",colour.data["lowering"],harmonics.labels[5,i])):
                for k,(root,string_length) in enumerate(zip(roots,powers)):
                    vector = {pair:1}
                    for _ in range(string_length+1):
                        vector = apply(lambda term: act(root,term),vector)
                    for dest,x in vector.items():
                        equations[tag,k,dest][column] = x
            if i == j:
                dest, s = reverse(pair)
                add(equations["exchange",dest],column,s)
                add(equations["exchange",pair],column,-1)
        if power is not None and power.degree >= 5:
            vectors = integer_kernel(equations.values(), len(slots))
            return [{p:x for p,x in zip(slots, v, strict=True) if x} for v in vectors]
        rows = []
        for eq in equations.values():
            den = lcm(*(int(fmpq(v).denominator) for v in eq.values()))
            rows.append([int(den*eq.get(k,0)) for k in range(len(slots))])
        if not slots:
            return []
        A = fmpz_mat(rows) if rows else fmpz_mat(0,len(slots))
        kernel, dim = A.nullspace()
        if not (A*kernel).is_zero():
            raise ArithmeticError("Invalid extremal coefficient")
        result = []
        for col in range(dim):
            values = [int(kernel[k,col]) for k in range(len(slots))]
            divisor = gcd(*values)
            result.append({p:x//divisor for p,x in zip(slots,values) if x})
        return result

    class SymmetricDescent(Mixed):
        def __init__(self):
            self.c, self.H, self.n = colour, harmonics, 5
            self.high_weight = {5:[colour.weight(h) for h in harmonics.high[5]]}
            self.low_weight = {5:[colour.weight(harmonics.low[5,i]) for i in range(2)]}
            self.vectors = {(i,j):{} for i in range(2) for j in range(2)}

        def add_action(self, out, root, vector, factor):
            for (col, pair), x in vector.items():
                for dest,y in act(root,pair).items():
                    add(out,(col,dest),factor*x*y)

    columns, types = [], []
    seed_vectors = {(i,j):{} for i in range(2) for j in range(2)}
    if weight is not None:
        if power is None:
            raise ValueError("Selecting a constituent requires a symmetric power of the minimal module")
        weight = tuple(weight)
        sectors = [(weight, isolated_casimir(colour, power.weights, power.degree, weight))]
    elif power is not None:
        highest = max(power.weights,key=lambda w:colour.scalar_product(w,colour.rho2))
        highest = tuple(power.degree*x for x in highest)
        eigen = colour.scalar_product(highest,tuple(x+y for x,y in zip(highest,colour.rho2)))
        if eigen != power.degree*(power.degree+11):
            raise ArithmeticError("The highest Cartan power has inconsistent Casimir eigenvalue")
        sectors = [((0,0,0,power.degree),int(eigen))]
    else:
        sectors = ([((0,0,0,0),0),((0,0,0,2),26),((2,0,0,0),40)] if scalar == "square"
                   else [((0,0,2,0),54)])
    def labels(key):
        return items(key) if scalar == "harmonic-three" else key
    for weight,eigenvalue in sectors:
        start = len(columns)
        for i in range(2):
            for j in range(i+1):
                basis = seeds(i,j,eigenvalue)
                u,v = tuple(harmonics.labels[5,i]),tuple(harmonics.labels[5,j])
                copies = tensor_multiplicity(u,v,weight)
                if i == j:
                    copies = (copies+exchange_trace(u,weight))//2
                if len(basis) != copies:
                    raise ArithmeticError(("Extremal and Weyl multiplicities differ", weight,i,j,len(basis),copies))
                for vector in basis:
                    col = len(columns)
                    columns.append(dict(ghosts=[i,j],weight=weight,
                                        seed=[[*labels(p),x] for p,x in sorted(vector.items())]))
                    seed_vectors[i,j].update({(col,p):v for p,v in vector.items()})
                    if i != j:
                        phase = harmonics.phase[5,j]/harmonics.phase[5,i]
                        for p,x in vector.items():
                            dest,s = reverse(p)
                            seed_vectors[j,i][col,dest] = phase*s*x
        types.append(dict(weight=weight,eigenvalue=eigenvalue,start=start,stop=len(columns)))
    if seeds_only:
        return dict(scalar=scalar, columns=columns, types=types)
    model = SymmetricDescent()
    if compact_certificate:
        if power is None or len(types) != 1:
            raise ValueError("The compact certificate requires one highest Cartan power")
        from seventh_mixed_kernel import compact_rank
        rows, receipt = compact_rank(model, seed_vectors, types[0], power)
        return dict(scalar=scalar,columns=columns,rows=rows,types=types,rational_substitution=receipt)
    matrix = {}
    batch = 2 if power is not None and power.degree >= 5 else len(columns)
    for first in range(0,len(columns),batch):
        model.vectors = {key:{term:x for term,x in values.items() if first <= term[0] < first+batch}
                         for key,values in seed_vectors.items()}
        for r in range(52):
            for (column,pair),value in model.test(0,0,r).items():
                matrix.setdefault((r,*labels(pair)),{})[column] = value
            if batch < len(columns) and r%4 == 3:
                model.upper_vector.cache_clear()
        model.upper_vector.cache_clear()
        model.lower_vector.cache_clear()
    data = []
    for key, row in sorted(matrix.items()):
        den = lcm(*(int(fmpq(v).denominator) for v in row.values()))
        data.append([*key,den,[int(den*row.get(i,0)) for i in range(len(columns))]])
    for item in types:
        lo,hi = item["start"],item["stop"]
        block = fmpz_mat([entry[-1][lo:hi] for entry in data])
        kernel, dim = block.nullspace()
        if not (block*kernel).is_zero() or dim + block.rank() != hi-lo:
            raise ArithmeticError("Invalid mixed-ghost nullity")
        generators = []
        for j in range(dim):
            v = [int(kernel[i,j]) for i in range(hi-lo)]
            divisor = gcd(*v) * (1 if next(x for x in v if x)>0 else -1)
            generators.append([x//divisor for x in v])
        item.update(rank=hi-lo-dim,free=dim,rational_kernel=generators)
    return dict(scalar=scalar,columns=columns,rows=data,types=types)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--scalar",choices=("square","harmonic-three",*CARTAN_POWERS),default="square")
    parser.add_argument("--minimal",type=Path,help="Pinned native 26-dimensional representation for its Cartan powers")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--compact",action="store_true",help="Save a rank minor and substitute every rational kernel vector on all colours")
    mode.add_argument("--seeds-only",action="store_true",help="Compute and count all exact extremal columns")
    parser.add_argument("--weight",nargs=4,type=int,help="Dynkin label of an isolated symmetric-power constituent")
    parser.add_argument("--out",type=Path,required=True)
    a = parser.parse_args()
    result = run(a.repository.resolve(),a.scalar,a.minimal,a.compact,a.weight,a.seeds_only)
    a.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(json.dumps(result["types"]),flush=True)
