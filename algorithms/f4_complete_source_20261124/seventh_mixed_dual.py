"""Check every mixed-ghost entry by transferring brackets to individual dual colour coordinates."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
import gzip
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from flint import fmpz_mat, nmod_mat

from seventh_spectators import native_paths


def check(repository, packet):
    native_paths(repository)
    from colour import Colour

    prime = 1009
    c = Colour()
    odd = packet["scalar"] == "harmonic-three"
    if packet["scalar"] not in ("square","harmonic-three"):
        raise ValueError("Unknown scalar module")
    columns = packet["columns"]
    size = len(columns)
    zero = np.zeros(size,dtype=np.int64)

    def mod(x):
        return int(x.numerator) * pow(int(x.denominator),-1,prime) % prime

    def ordered(ids):
        if odd and len(set(ids)) != len(ids):
            return (),0
        inv = sum(x>y for i,x in enumerate(ids) for y in ids[i+1:]) if odd else 0
        return tuple(sorted(ids)),(-1)**inv

    base = {}
    def add_base(i,j,monomial,col,x):
        key = (i,j,monomial)
        if key not in base:
            base[key] = zero.copy()
        base[key][col] = (base[key][col]+mod(x)) % prime
    mirror = [(int(i),Fraction(v)) for i,v in c.data["longest_weyl"]]
    def opposite(monomial):
        key,sign = ordered([mirror[k][0] for k in monomial])
        for k in monomial:
            sign *= mirror[k][1]
        return key,sign
    phase = []
    for h in c.high[5]:
        v = Fraction(1)
        for k in range(52):
            if h & (1<<k):
                v *= mirror[k][1]
        phase.append(v)
    for col,entry in enumerate(columns):
        i,j = entry["ghosts"]
        for *ids,val in entry["seed"]:
            m = tuple(ids)
            add_base(i,j,m,col,c.low_sign[5,j]*val)
            if i != j:
                dst,x = opposite(m)
                add_base(j,i,dst,col,c.low_sign[5,i]*x*phase[j]*val/phase[i])

    # For each individual output monomial, transpose the ordered product rule.
    incoming = defaultdict(list)
    for root in range(4,52):
        for k in range(52):
            for j in c.br[root][k]:
                incoming[root,j].append(k)
    @cache
    def transpose(root, dst):
        candidates = set()
        for k,j in enumerate(dst):
            for i in incoming[root,j]:
                value,sign = ordered((*dst[:k],i,*dst[k+1:]))
                if sign:
                    candidates.add(value)
        terms = []
        for src in candidates:
            amount = 0
            for k,i in enumerate(src):
                for j,x in c.br[root][i].items():
                    value,sign = ordered((*src[:k],j,*src[k+1:]))
                    if sign and value == dst:
                        amount += x*sign
            if amount:
                terms.append((src,int(amount)%prime))
        return terms

    highest = {c.weight(h):(i,h) for i,h in enumerate(c.high[5])}
    lowest = {c.weight(c.low[5,i]):(i,c.low[5,i]) for i in range(len(c.high[5]))}
    @cache
    def coefficient(weight, sign):
        other = tuple(x+sign*y for x,y in zip(weight,c.rho2))
        den = 90-c.scalar_product(weight,other)
        return mod(-2/den) if den>0 else 0
    roots = [(e,f,mod(g)) for e,f,g in c.roots]

    @lru_cache(130000)
    def evaluate(u,v,t):
        wu,wv = c.weight(u),c.weight(v)
        if wu in highest:
            i,h = highest[wu]
            if h != u:
                return zero
            if wv in lowest:
                j,low = lowest[wv]
                return base.get((i,j,t),zero) if v == low else zero
            factor = coefficient(wv,-1)
            if not factor:
                return zero
            out = zero.copy()
            for e,f,metric in roots:
                for vv,x in c.act(f,v).items():
                    for s,y in transpose(e,t):
                        out -= (metric*x*y % prime)*evaluate(u,vv,s)
        else:
            factor = coefficient(wu,1)
            if not factor:
                return zero
            out = zero.copy()
            for e,f,metric in roots:
                for uu,x in c.act(e,u).items():
                    for vv,y in c.act(f,v).items():
                        out += (metric*x*y % prime)*evaluate(uu,vv,t)
                    for s,y in transpose(f,t):
                        out -= (metric*x*y % prime)*evaluate(uu,v,s)
        return (out % prime)*factor % prime

    # Raise both arguments of the integral bracket with the supplied inverse metric.
    delta = [defaultdict(Fraction) for _ in range(52)]
    duals = [[(j,Fraction(str(x))) for (k,j),x in c.inverse.items() if k==i] for i in range(52)]
    for i,j in combinations(range(52),2):
        for out,x in c.br[i][j].items():
            for (r,k),g in c.metric.items():
                if k == out:
                    for a,ii in duals[i]:
                        for b,jj in duals[j]:
                            delta[r][a,b] += x*g*ii*jj
                            delta[r][b,a] -= x*g*ii*jj

    lookup = {tuple(line[:-2]):line[-2:] for line in packet["rows"]}
    if len(lookup) != len(packet["rows"]):
        raise ValueError("Repeated original row")
    by_weight = defaultdict(list)
    basis = combinations(range(52),3) if odd else combinations_with_replacement(range(52),2)
    for t in basis:
        by_weight[tuple(map(sum,zip(*(c.weights[i] for i in t))))].append(t)
    high, low = c.high[4][0],c.low[4,0]
    all_rows = []
    for r in range(52):
        terms = []
        for (a,b),x in delta[r].items():
            if not x or high>>a&1 or low>>b&1:
                continue
            sign = (-1)**(((high&((1<<a)-1)).bit_count()+(low&((1<<b)-1)).bit_count()) % 2)
            terms.append((high|(1<<a),low|(1<<b),mod(sign*x)))
        for t in by_weight[c.weights[r]]:
            row = zero.copy()
            for u,v,z in terms:
                row += z*evaluate(u,v,t)
            row %= prime
            den,values = lookup.pop((r,*t),(1,[0]*size))
            if not np.array_equal(row,np.array([(x%prime)*pow(den,-1,prime)%prime for x in values])):
                raise ArithmeticError(("Incorrect mixed coefficient",r,t))
            all_rows.append(row.tolist())
    if lookup:
        raise ArithmeticError("The native packet includes coordinates outside the allowed weights")
    results = []
    for group in packet["types"]:
        lo,hi = group["start"],group["stop"]
        matrix = nmod_mat([row[lo:hi] for row in all_rows],prime)
        reduced,lower = matrix.rref()
        cols = [next(k for k in range(hi-lo) if reduced[i,k]) for i in range(lower)]
        row_test = nmod_mat([[row[lo+k] for k in cols] for row in all_rows],prime)
        transposed,count = row_test.transpose().rref()
        if count != lower:
            raise ArithmeticError("Independent coefficient columns changed rank")
        rows = [next(k for k in range(len(all_rows)) if transposed[i,k]) for i in range(lower)]
        determinant = int(nmod_mat([[all_rows[r][lo+k] for k in cols] for r in rows],prime).det())
        exact = fmpz_mat([r[-1][lo:hi] for r in packet["rows"]])
        kernel = fmpz_mat(group["rational_kernel"]).transpose()
        dim = kernel.rank()
        if (not determinant or not (exact*kernel).is_zero() or lower+dim != hi-lo
                or (lower,dim)!=(group["rank"],group["free"])):
            raise ArithmeticError("Independent lower rank and rational kernel do not exhaust the source")
        results.append(dict(weight=group["weight"],rank=lower,nullity=dim,rows=rows,
                            columns=cols,determinant_mod_prime=determinant))
    return dict(prime=prime,external_colours=52,possible_rows=len(all_rows),seed_columns=size,
                checked_coefficients=len(all_rows)*size,types=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","packet","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a = p.parse_args()
    data = a.packet.read_bytes()
    result = check(a.repository.resolve(),json.loads(gzip.decompress(data) if a.packet.suffix==".gz" else data))
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)
