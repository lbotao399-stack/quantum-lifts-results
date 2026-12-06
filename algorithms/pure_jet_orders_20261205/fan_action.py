"""The native SU(N) fan on cyclic multitraces at every positive order allowed by a word."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial

from fan_moments import jet_terms


def reorder(original, target, odd):
    position={x:i for i,x in enumerate(target)}
    order=[position[x] for x in original if odd(x)]
    return (-1)**sum(i>j for k,i in enumerate(order) for j in order[k+1:])


@lru_cache(16384)
def theta_rule(inputs):
    n=len(inputs)-1
    missing=[tuple(i for i,s in enumerate(inputs) if f not in s) for f in range(3)]
    if any(len(indices)>1 for indices in missing):
        return ()
    # For one flavour the edge choices are left up to the unique omitted vertex,
    # then right. A surplus flavour can remain only on one of the two output fields.
    choices=[indices or (0,n) for indices in missing]
    theta=[(i,f) for i,s in enumerate(inputs) for f in s]
    fields=[("input",i) for i in range(n+1)]
    factors=[v for i,s in enumerate(inputs) for v in [(i,f) for f in s]+[fields[i]]]
    def input_odd(x):
        return (len(inputs[x[1]])+1)%2 if x[0]=="input" else 1
    sign=reorder(factors,theta+fields,input_odd)*(-1)**len(theta)
    result=Counter()
    for omitted in product(*choices):
        pref=[(i+int(i>=omitted[f]),f) for i in range(n) for f in range(3)]
        first=tuple(f for f in inputs[0] if omitted[f]==0)
        last=tuple(f for f in inputs[-1] if omitted[f]==n)
        leaves=pref+[(0,f) for f in first]+["D"]+[(n,f) for f in last]+["E"]
        def output_odd(x):
            return (len(first)+1)%2 if x=="D" else (len(last)+1)%2 if x=="E" else 1
        result[first,last]+=sign*(-1)**sum(n-h for h in omitted)*reorder(leaves,theta+["D","E"],output_odd)
    return tuple((c,s,t) for (s,t),c in sorted(result.items()) if c)


@lru_cache(16384)
def colour_terms(lengths,path,colours):
    # The commutators cancel the scalar subtraction in the SU completeness relation.
    # Use the pinned ordered Fierz cut/join for each pair of colour generators.
    from q2d_exact import contract
    n=len(path)-1
    offsets=[0]
    for length in lengths:
        offsets.append(offsets[-1]+length)
    traces=[range(i,j) for i,j in zip(offsets,offsets[1:])]
    tokens=tuple(-i-1 for i in range(n))
    replacements={path[0]:(tokens[0],path[0]),path[-1]:(tokens[-1],path[-1])}
    for k in range(1,n):
        replacements[path[k]]=(tokens[k-1],tokens[k])
    output=Counter()
    for reverse in product((0,1),repeat=n+1):
        leg={i:(replacements[i][::-1] if flag else replacements[i]) for i,flag in zip(path,reverse,strict=True)}
        necks=[[v for i in tr for v in leg.get(i,(i,))] for tr in traces]
        for token in tokens:
            ((factor,necks),)=contract(necks,token,"SU")
            if factor!=1:
                raise ArithmeticError("Unexpected SU colour contraction")
        if any(len(tr)==1 for tr in necks):
            continue
        # All live labels are distinct. Choose an orientation-preserving start in
        # each trace. The output Koszul permutation is taken once on these cycles.
        cycles=tuple(sorted(min(tuple(tr[k:]+tr[:k]) for k in range(len(tr))) for tr in necks if tr))
        output[cycles]+=(-1)**sum(reverse)*colours**sum(not tr for tr in necks)
    return tuple((cycles,c) for cycles,c in sorted(output.items()) if c)


def act_word(word,n,colours,both_paths=False):
    from fortuity.full.letters import is_ferm
    from su_trace_adapter_v1 import canonical_multi
    if type(n)!=int or n<1 or type(colours)!=int or colours<3:
        raise ValueError("Expected a positive fan order and at least three SU colours")
    letters=[l for tr in word for l in tr]
    lengths=tuple(map(len,word))
    if any(length<2 for length in lengths):
        raise ValueError("An SU native trace has at least two letters")
    if len(letters)<n+1 or any(sum(f in l[2] for l in letters)<n for f in range(3)):
        return {}
    slots=tuple(range(len(letters)))
    parity=tuple(int(is_ferm(l)) for l in letters)
    coefficient=Fraction((-1)**(n+1)*2**n,factorial(n)**3*(n+1)*(2 if both_paths else 1))
    output=defaultdict(Fraction)
    for selected in combinations(slots,n+1):
        if any(sum(f not in letters[i][2] for i in selected)>1 for f in range(3)):
            continue
        rest=tuple(i for i in slots if i not in selected)
        for path in permutations(selected):
            if not both_paths and path[0]>path[-1]:
                continue
            rule=theta_rule(tuple(letters[i][2] for i in path))
            if not rule:
                continue
            ribbons=colour_terms(lengths,path,colours)
            if not ribbons:
                continue
            left,right=path[0],path[-1]
            front=reorder(slots,path+rest,parity.__getitem__)
            jets=jet_terms(tuple(letters[i][:2] for i in path))
            for c0,sd,se in rule:
                newpar=list(parity)
                newpar[left],newpar[right]=(len(sd)+1)%2,(len(se)+1)%2
                for cycles,colour in ribbons:
                    written=tuple(v for tr in cycles for v in tr)
                    sign=reorder(written,(left,right)+rest,newpar.__getitem__)
                    factor=coefficient*front*c0*colour*sign
                    for c,first,last in jets:
                        output_letters=list(letters)
                        output_letters[left],output_letters[right]=first+(sd,),last+(se,)
                        orient,w=canonical_multi(tuple(tuple(output_letters[i] for i in tr) for tr in cycles))
                        if orient:
                            output[w]+=orient*factor*c
    return {w:c for w,c in output.items() if c}


def act(expression,n,colours,both_paths=False):
    output=defaultdict(Fraction)
    for word,c in expression.items():
        for w,value in act_word(word,n,colours,both_paths).items():
            output[w]+=c*value
    return {w:c for w,c in output.items() if c}
