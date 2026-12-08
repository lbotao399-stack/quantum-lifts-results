"""Check every mixed-ghost entry by transferring brackets to individual dual colour coordinates."""
import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache, lru_cache
import gzip
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import lcm, prod
from pathlib import Path

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, nmod_mat

from seventh_spectators import native_paths


def minimal_weyl(c, rep):
    """Build the Weyl representative from root SL2 matrices and its native torus factor."""
    adj = [fmpq_mat([[c.br[r][j].get(i,0) for j in range(52)] for i in range(52)]) for r in range(52)]
    actions = [fmpq_mat(m.tolist()) for m in rep]
    simple = c.data["raising"]
    identity = lambda size: fmpq_mat([[int(i==j) for j in range(size)] for i in range(size)])

    def exponential(x):
        term = identity(x.nrows())
        result = term
        zero = fmpq_mat(x.nrows(),x.nrows())
        for power in range(1,x.nrows()+1):
            term = (term*x)/power
            if term == zero:
                return result
            result = result+term
        raise ArithmeticError("A simple-root action is not nilpotent")

    def longest(matrices):
        element = identity(matrices[0].nrows())
        for e,f in zip(simple,c.data["lowering"],strict=True):
            root_value = sum(v*c.weights[e][i] for i,v in c.br[e][f].items())
            positive = exponential(matrices[e])
            negative = exponential((-fmpq(2,root_value))*matrices[f])
            element = element*positive*negative*positive
        return element**6

    action = longest(adj)
    native = [(int(i),fmpq(v)) for i,v in c.data["longest_weyl"]]
    ratios = []
    for e in simple:
        f=c.opposite[e]
        dest,coefficient=native[f]
        if dest!=e or not action[e,f]:
            raise ArithmeticError("The longest root word has a different Weyl action")
        ratios.append(coefficient/action[e,f])
    roots = fmpq_mat([[c.weights[e][i] for e in simple] for i in range(4)]).inv()
    def torus(weight):
        coeff = roots*fmpq_mat([[v] for v in weight])
        if any(x.denominator!=1 for x in coeff.entries()):
            raise ArithmeticError("An F4 weight is outside the root lattice")
        return prod(t**int(a) for t,a in zip(ratios,coeff.entries(),strict=True))
    for j,(dest,v) in enumerate(native):
        for i,w in enumerate(c.weights):
            if torus(w)*action[i,j] != (v if i==dest else 0):
                raise ArithmeticError("The root word and torus fail the native adjoint Weyl matrix")
    weights=[tuple(int(m[i,i]) for m in rep[:4]) for i in range(26)]
    element=longest(actions)
    lift=[]
    for j in range(26):
        nz=[(i,torus(w)*element[i,j]) for i,w in enumerate(weights) if element[i,j]]
        if len(nz)!=1 or abs(nz[0][1])!=1:
            raise ArithmeticError("The minimal Weyl representative is not a signed permutation")
        lift.append((nz[0][0],int(nz[0][1])))
    return weights,lift


def check_minimal_seeds(c, degree, packet, weights, mirror, actions, prime):
    """Act on each supplied integral polynomial and test its extremal-vector equations."""
    from intermediate_rank import exchange_trace, pure_current, tensor_multiplicity

    def act(root, polynomial):
        result = defaultdict(int)
        for word, coefficient in polynomial.items():
            for site, value in enumerate(word):
                for replacement, entry in actions[root][value].items():
                    key = tuple(sorted((*word[:site], replacement, *word[site+1:])))
                    result[key] += coefficient*entry
        return {k:v for k,v in result.items() if v}

    highest = [c.weight(h) for h in c.high[5]]
    labels = sorted(pure_current(5,0), reverse=True)
    group, = packet["types"]
    target = tuple(group["weight"])
    if target == (0,0,0,degree):
        eigenvalue = degree*(degree+11)
    else:
        from seventh_minimal_scalar import isolated_casimir
        eigenvalue = isolated_casimir(c,weights,degree,target)
    columns = packet["columns"]
    if (tuple(group["weight"]),group["eigenvalue"],group["start"],group["stop"]) != (
            target,eigenvalue,0,len(columns)):
        raise ValueError("The scalar type or column interval differs from the highest Cartan power")
    bases = defaultdict(list)
    for entry in columns:
        i,j = entry["ghosts"]
        if not 0 <= j <= i < 2 or tuple(entry["weight"]) != target:
            raise ValueError("Invalid ghost channel or scalar weight")
        w = tuple(u-v for u,v in zip(highest[i],highest[j],strict=True))
        seed = {}
        for *parts, coefficient in entry["seed"]:
            word = tuple(parts)
            if (len(word) != degree or any(type(k) != int or not 0 <= k < 26 for k in word)
                    or tuple(sorted(word)) != word or word in seed or type(coefficient) != int or not coefficient
                    or tuple(map(sum,zip(*(weights[k] for k in word)))) != w):
                raise ValueError("Invalid extremal monomial")
            seed[word] = coefficient
        if i == j:
            moved = {tuple(sorted(mirror[k][0] for k in word)): x*prod(mirror[k][1] for k in word)
                     for word,x in seed.items()}
            if seed != moved:
                raise ArithmeticError("A symmetric ghost seed fails the Weyl exchange test")
        for roots,strings in ((c.data["raising"],labels[j]),(c.data["lowering"],labels[i])):
            for root,limit in zip(roots,strings,strict=True):
                vector = seed
                for _ in range(limit+1):
                    vector = act(root,vector)
                if vector:
                    raise ArithmeticError("An extremal seed violates a simple-root string equation")
        # Move positive-root operators to the right, so their Cartan commutators
        # contribute (w,w+2rho) on this entire weight space.
        shift = c.scalar_product(w,tuple(a+b for a,b in zip(w,c.rho2))) - eigenvalue
        scale = lcm(int(shift.denominator), *(int(g.denominator) for _,_,g in c.roots))
        residual = defaultdict(int, {word:int(scale*shift)*x for word,x in seed.items()})
        for e,f,g in c.roots:
            coefficient = int(2*scale*g)
            for word,x in act(f,act(e,seed)).items():
                residual[word] += coefficient*x
        if any(residual.values()):
            raise ArithmeticError("The normally ordered Casimir has the wrong eigenvalue")
        bases[i,j].append(seed)

    spaces = []
    for i in range(2):
        for j in range(i+1):
            basis = bases[i,j]
            support = sorted({word for vector in basis for word in vector})
            rank = nmod_mat([[v.get(word,0)%prime for word in support] for v in basis],prime).rank()
            multiplicity = tensor_multiplicity(labels[i], labels[j], target)
            if i == j:
                multiplicity = (multiplicity + exchange_trace(labels[i],target))//2
            if rank != len(basis) or rank != multiplicity:
                raise ArithmeticError("The independent seed rank differs from the character multiplicity")
            spaces.append(dict(ghosts=[i,j],columns=len(basis),rank=rank))
    return spaces


def check(repository, packet, minimal=None, minor_only=False, batch_minor=False):
    native_paths(repository)
    from colour import Colour

    prime = 1009
    c = Colour()
    odd = packet["scalar"] == "harmonic-three"
    degree = {"minimal-cube":3,"minimal-fourth":4,"minimal-fifth":5,"minimal-sixth":6}.get(packet["scalar"])
    if not degree and packet["scalar"] not in ("square","harmonic-three"):
        raise ValueError("Unknown scalar module")
    if batch_minor and not (degree and minor_only):
        raise ValueError("Batched transposition requires a Cartan-power coordinate minor")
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

    mirror = [(int(i),Fraction(v)) for i,v in c.data["longest_weyl"]]
    scalar_mirror, scalar_weights, scalar_actions = mirror, c.weights, c.br
    if degree:
        from seventh_minimal_scalar import matrices
        rep = matrices(minimal or repository/"algorithms/f4_resume_20261204/native26.json.gz")
        scalar_weights, scalar_mirror = minimal_weyl(c,rep)
        scalar_actions = [[{i:int(m[i,j]) for i in range(26) if m[i,j]} for j in range(26)] for m in rep]
        seed_spaces = check_minimal_seeds(c,degree,packet,scalar_weights,scalar_mirror,scalar_actions,prime)
    def opposite(monomial):
        key,sign = ordered([scalar_mirror[k][0] for k in monomial])
        for k in monomial:
            sign *= scalar_mirror[k][1]
        return key,sign
    phase = []
    for h in c.high[5]:
        v = Fraction(1)
        for k in range(52):
            if h & (1<<k):
                v *= mirror[k][1]
        phase.append(v)
    def seed_entries():
        for col,entry in enumerate(columns):
            i,j = entry["ghosts"]
            for *ids,val in entry["seed"]:
                m = tuple(ids)
                yield (i,j,m),col,c.low_sign[5,j]*val
                if i != j:
                    dst,x = opposite(m)
                    yield (j,i,dst),col,c.low_sign[5,i]*x*phase[j]*val/phase[i]

    base = {}
    for key,col,value in seed_entries():
        if key not in base:
            base[key] = zero.copy()
        base[key][col] = (base[key][col]+mod(value)) % prime

    # For each individual output monomial, transpose the ordered product rule.
    incoming = defaultdict(list)
    for root in range(4,52):
        for k in range(len(scalar_weights)):
            for j in scalar_actions[root][k]:
                incoming[root,j].append(k)
    @lru_cache(48000)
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
                for j,x in scalar_actions[root][i].items():
                    value,sign = ordered((*src[:k],j,*src[k+1:]))
                    if sign and value == dst:
                        amount += x*sign
            if amount:
                terms.append((src,int(amount)))
        return terms

    highest = {c.weight(h):(i,h) for i,h in enumerate(c.high[5])}
    lowest = {c.weight(c.low[5,i]):(i,c.low[5,i]) for i in range(len(c.high[5]))}
    @cache
    def coefficient(weight, sign):
        other = tuple(x+sign*y for x,y in zip(weight,c.rho2))
        den = 90-c.scalar_product(weight,other)
        return -2/den if den>0 else 0

    def evaluator(seeds, origin, scalar, reduce):
        roots = [(e,f,scalar(g)) for e,f,g in c.roots]

        @cache
        def factor_at(w,sign):
            return scalar(coefficient(w,sign))

        @lru_cache(100000)
        def evaluate(u,v,t):
            wu,wv = c.weight(u),c.weight(v)
            if wu in highest:
                i,h = highest[wu]
                if h != u:
                    return origin
                if wv in lowest:
                    j,low = lowest[wv]
                    return seeds.get((i,j,t),origin) if v == low else origin
                factor = factor_at(wv,-1)
            else:
                factor = factor_at(wu,1)
            if not factor:
                return origin
            out = origin.copy() if isinstance(origin,np.ndarray) else origin
            if wu in highest:
                for e,f,metric in roots:
                    for vv,x in c.act(f,v).items():
                        for s,y in transpose(e,t):
                            out -= reduce(metric*x*y)*evaluate(u,vv,s)
            else:
                for e,f,metric in roots:
                    for uu,x in c.act(e,u).items():
                        for vv,y in c.act(f,v).items():
                            out += reduce(metric*x*y)*evaluate(uu,vv,t)
                        for s,y in transpose(f,t):
                            out -= reduce(metric*x*y)*evaluate(uu,v,s)
            return reduce(reduce(out)*factor)
        return evaluate

    evaluate = evaluator(base,zero,mod,lambda v:v%prime)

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
    basis = combinations(range(52),3) if odd else combinations_with_replacement(range(len(scalar_weights)),degree or 2)
    allowed_weights = set(c.weights)
    for t in basis:
        weight = tuple(map(sum,zip(*(scalar_weights[i] for i in t))))
        if weight in allowed_weights:
            by_weight[weight].append(t)
    high, low = c.high[4][0],c.low[4,0]
    all_rows = []
    compact = "rational_substitution" in packet or minor_only
    bracket = []
    for r in range(52):
        terms = []
        for (a,b),x in delta[r].items():
            if not x or high>>a&1 or low>>b&1:
                continue
            sign = (-1)**(((high&((1<<a)-1)).bit_count()+(low&((1<<b)-1)).bit_count()) % 2)
            terms.append((high|(1<<a),low|(1<<b),sign*x))
        bracket.append(terms)
        modular_terms = [(u,v,mod(z)) for u,v,z in terms]
        if batch_minor:
            selected = [t for t in by_weight[c.weights[r]] if (r,*t) in lookup]
            if not selected:
                continue
            from seventh_transpose_rows import transpose_rows
            batched = transpose_rows(c,prime,degree,scalar_weights,scalar_actions,base,mod,terms,selected)
        for t in by_weight[c.weights[r]]:
            if compact and (r,*t) not in lookup:
                continue
            if batch_minor:
                row = batched[t]
            else:
                row = zero.copy()
                for u,v,z in modular_terms:
                    row += z*evaluate(u,v,t)
                row %= prime
            den,values = lookup.pop((r,*t),(1,[0]*size))
            if not np.array_equal(row,np.array([(x%prime)*pow(den,-1,prime)%prime for x in values])):
                raise ArithmeticError(("Incorrect mixed coefficient",r,t))
            all_rows.append(row.tolist())
    if lookup:
        raise ArithmeticError("The native packet includes coordinates outside the allowed weights")
    evaluate.cache_clear()
    coordinates = sum(len(by_weight[w]) for w in c.weights)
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
        if minor_only:
            if not determinant:
                raise ArithmeticError("The selected coordinate minor vanishes")
            results.append(dict(weight=group["weight"],rank_lower=lower,rows=rows,
                                columns=cols,determinant_mod_prime=determinant))
            continue
        exact = fmpz_mat([r[-1][lo:hi] for r in packet["rows"]])
        kernel = fmpz_mat(group["rational_kernel"]).transpose()
        dim = kernel.rank()
        if (not determinant or not (exact*kernel).is_zero() or lower+dim != hi-lo
                or (lower,dim)!=(group["rank"],group["free"])):
            raise ArithmeticError("Independent lower rank and rational kernel do not exhaust the source")
        results.append(dict(weight=group["weight"],rank=lower,nullity=dim,rows=rows,
                            columns=cols,determinant_mod_prime=determinant))
    result = dict(prime=prime,external_colours=52,possible_rows=coordinates,seed_columns=size,
                  checked_coefficients=len(all_rows)*size,types=results)
    if degree:
        result["verified_seed_spaces"] = seed_spaces
    if compact and not minor_only:
        group, = packet["types"]
        vectors = group["rational_kernel"]
        identity = lambda x:x
        for vector in vectors:
            seeds = defaultdict(fmpq)
            for key,k,x in seed_entries():
                seeds[key] += vector[k]*fmpq(int(x.numerator),int(x.denominator))
            exact = evaluator(seeds,fmpq(0),identity,identity)
            for r,terms in enumerate(bracket):
                weighted = [(u,v,fmpq(z.numerator,z.denominator)) for u,v,z in terms]
                for t in by_weight[c.weights[r]]:
                    if sum(z*exact(u,v,t) for u,v,z in weighted):
                        raise ArithmeticError(("Nonzero rational Ward coefficient",r,t))
            exact.cache_clear()
        result["rational_substitution"] = dict(external_colours=52,coordinates_per_vector=coordinates,
                                                rational_residuals_checked=len(vectors)*coordinates,
                                                nonzero_residuals=0)
        if result["rational_substitution"] != packet["rational_substitution"]:
            raise ArithmeticError("The direct and transposed rational checks cover different coordinates")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","packet","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--minimal",type=Path,help="Pinned minimal-representation matrices")
    p.add_argument("--minor-only",action="store_true",
                   help="Check selected coordinate rows and report only rank lower bounds")
    p.add_argument("--batch-minor",action="store_true",
                   help="Pull selected Cartan-power coordinate rows back in batches")
    a = p.parse_args()
    data = a.packet.read_bytes()
    minor_only = a.minor_only or a.batch_minor
    result = check(a.repository.resolve(),json.loads(gzip.decompress(data) if a.packet.suffix==".gz" else data),
                   a.minimal,minor_only,a.batch_minor)
    if minor_only:
        result["packet_sha256"] = sha256(data).hexdigest()
    a.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)
