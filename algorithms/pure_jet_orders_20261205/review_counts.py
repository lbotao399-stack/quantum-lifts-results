"""Check finite-colour dimensions by Weyl alternation and diagonal dimensions by colour occupancies."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import factorial, prod
from pathlib import Path


@cache
def partitions(total, limit):
    if not total:
        return ((),)
    return tuple((j,)+tail for j in range(1,min(total,limit)+1)
                 for tail in partitions(total-j,j))


def sign(sequence):
    return (-1)**sum(a>b for i,a in enumerate(sequence) for b in sequence[i+1:])


@cache
def signed_permutations(n):
    return tuple((p,sign(p)) for p in permutations(range(n)))


@cache
def power_sum_coefficient(cycles, exponents):
    if not cycles:
        return int(not any(exponents))
    first = cycles[0]
    out = 0
    for i,v in enumerate(exponents):
        if v<first:
            continue
        after = (*exponents[:i],v-first,*exponents[i+1:])
        out += power_sum_coefficient(cycles[1:],tuple(sorted(after,reverse=True)))
    return out


@cache
def end_invariants(n, cycles):
    high = sum(cycles)
    norm = 0
    for shape in partitions(high,high):
        if len(shape)>n:
            continue
        highest = (*shape,*(0 for _ in range(n-len(shape))))
        chi = 0
        for perm,parity in signed_permutations(n):
            exp = tuple(k-i+p for i,(k,p) in enumerate(zip(highest,perm)))
            if min(exp)>=0:
                chi += parity*power_sum_coefficient(cycles,tuple(sorted(exp,reverse=True)))
        norm += chi*chi
    return norm


@cache
def traceless_species(count, odd):
    result = Counter()
    for j in (range(count+1) if odd else (count-1,count)):
        if j<0:
            continue
        for cycles in partitions(j,j):
            z = prod(k**m*factorial(m) for k,m in Counter(cycles).items())
            parity = count-j+(j-len(cycles) if odd else 0)
            result[cycles] += Fraction((-1)**parity,z)
    return result


@cache
def singlets(n, kinds):
    terms = {():1}
    for m, odd in kinds:
        updated = Counter()
        for known, x in terms.items():
            for extra,y in traceless_species(m,odd).items():
                updated[tuple(sorted(known+extra,reverse=True))] += x*y
        terms = updated
    value = sum(x*end_invariants(n,cycles) for cycles,x in terms.items() if x)
    if value.denominator != 1:
        raise ArithmeticError("Fractional invariant count")
    return int(value)


def content_inventory(weight,length):
    alphabet = []
    for a in range(weight[0]+1):
        for b in range(weight[1]+1):
            for size in range(4):
                for t in combinations(range(3),size):
                    w=(a,b,*(int(k in t) for k in range(3)))
                    if sum(w) and all(i<=j for i,j in zip(w,weight)) and sum(w)-1<=sum(weight)-length:
                        alphabet.append(((a,b,t),w))
    alphabet.sort(key=lambda item:-sum(item[1]))
    def visit(start,mu,left,present):
        if sum(mu)==left:
            unit={(1,0,0,0,0):(1,0,()),(0,1,0,0,0):(0,1,()),
                  (0,0,1,0,0):(0,0,(0,)),(0,0,0,1,0):(0,0,(1,)),(0,0,0,0,1):(0,0,(2,))}
            base = tuple(l for w,l in unit.items() for _ in range(mu[w.index(1)]))
            yield tuple(sorted(present+base))
            return
        if not left:
            return
        for i in range(start,len(alphabet)):
            l,w = alphabet[i]
            if sum(w)==1:
                break
            after=tuple(a-b for a,b in zip(mu,w))
            if min(after)>=0 and sum(after)>=left-1:
                yield from visit(i,after,left-1,present+(l,))
    return set(visit(0,tuple(weight),length,()))


def diagonal_by_occupancy(n, weight):
    # All weights up to the supplied one. Nonempty colour monomials may be
    # repeated precisely when exchanging the two copies has positive sign.
    zero = (0,)*5
    table = {(0,zero):1}
    for term in product(*(range(min(m,1)+1) if k<2 else range(m+1) for k,m in enumerate(weight))):
        if not any(term):
            continue
        updated = dict(table)
        for (slots,degree),count in table.items():
            cap = min(n-slots, min((s-d)//t for s,d,t in zip(weight,degree,term) if t))
            if (term[0]+term[1])%2:
                cap = min(cap,1)
            for k in range(1,cap+1):
                key = slots+k,tuple(d+k*t for d,t in zip(degree,term))
                updated[key] = updated.get(key,0)+count
        table = updated
    full=Counter()
    for (_,degree),count in table.items():
        full[degree] += count
    result=0
    for removed in product(*(range(m+1) if k<2 else range(min(1,m)+1) for k,m in enumerate(weight))):
        result += (-1)**sum(removed)*full[tuple(t-r for t,r in zip(weight,removed))]
    return result


def check(inventory,fibres):
    n=int(inventory["group"][3:-1])
    p=inventory["power"]
    if fibres["group"]!=inventory["group"] or fibres["target"]!=[p,p,0,0,0]:
        raise ValueError("Mismatched native target")
    grades=inventory["grades"]
    if len(grades)!=3*(p+1) or len(fibres["grades"])!=p+1:
        raise ValueError("Incomplete charge interval")
    dimensions = []
    profiles_checked=0
    for i in range(p+1):
        weight=(p-i,p-i,i,i,i)
        dim=[]
        for pos,deficit in enumerate((2,1,0)):
            block=grades[3*i+pos]
            length=sum(weight)-deficit
            if (block["order"],tuple(block["weight"]),block["length"])!=(i,weight,length):
                raise ValueError("Wrong native grading")
            remaining=content_inventory(weight,length)
            total=0
            for row in block["contents"]:
                entries=[((a,b,tuple(t)),m) for (a,b,t),m in row["letters"]]
                content=tuple(sorted(l for l,m in entries for _ in range(m)))
                if content not in remaining:
                    raise ValueError("Missing or duplicated native content")
                remaining.remove(content)
                types=tuple(sorted((m,len(l[2])%2==0) for l,m in entries))
                d=singlets(n,types)
                if d!=row["dimension"]:
                    raise ArithmeticError("Weyl multiplicity disagrees")
                profiles_checked+=1
                total+=d
            if remaining or total!=block["dimension"]:
                raise ArithmeticError("Incomplete native cochain count")
            dim.append(total)
        top=diagonal_by_occupancy(n,weight)
        rank=dim[2]-top
        rec=fibres["grades"][i]
        if (rec["classical_rank"],rec["homogeneous_correction_dimension"],rec["target_classes"])!=(rank,dim[1]-rank,top):
            raise ArithmeticError("Cartan or homogeneous dimension disagrees")
        dimensions.append([*dim,top,rank,dim[1]-rank])
    free=[d[-1] for d in dimensions]
    if (fibres["maximum_incoming_order"]!=p or fibres["incoming_ranks"]!=[0]*p or
            fibres["fixed_leading_source_completion_dimensions"]!=[sum(free[:i]) for i in range(p+1)]):
        raise ArithmeticError("Order cutoff or affine-fibre dimensions differ")
    return {"group":inventory["group"],"power":p,"contents_checked":profiles_checked,
            "grades_in_order":[ "predecessor","middle","maximal","diagonal","classical_rank","middle_kernel"],
            "dimensions":dimensions,"distinct_endomorphism_cycle_types":end_invariants.cache_info().currsize}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("inventory","fibres","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    report=check(json.loads(args.inventory.read_bytes()),json.loads(args.fibres.read_bytes()))
    args.out.write_text(json.dumps(report,indent=2)+"\n")
    print(report["contents_checked"], report["dimensions"])
