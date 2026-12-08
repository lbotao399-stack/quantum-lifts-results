"""Evaluate polarized words on explicit traceless integer matrices and certify each finite trace chart."""
from collections import Counter
from functools import cache
from itertools import permutations, product
from math import lcm

from flint import nmod_mat
import numpy as np

from trace_relations import trace_type


@cache
def verify_type(colours, profile):
    from fortuity.full.words import multitraces_with_letters
    alphabet, words, basis, chart, _ = trace_type(colours, profile)
    content = tuple(l for l, (m, _) in zip(alphabet, profile, strict=True) for _ in range(m))
    if set(words) != set(multitraces_with_letters(content,len(content))):
        raise ArithmeticError("Direct trace enumeration gives different stable words")
    copies = {l: m if odd else 1 for l,(m,odd) in zip(alphabet,profile,strict=True)}
    slots = {(l,j):i for i,(l,j) in enumerate((l,j) for l in alphabet for j in range(copies[l]))}
    recipes = []
    for w in words:
        factors = Counter()
        for choice in product(*(permutations(range(copies[l])) for l in alphabet)):
            labels = {l: iter(seq) for l,seq in zip(alphabet,choice,strict=True)}
            odd,necklaces = [],[]
            for tr in w:
                ids = []
                for l in tr:
                    if not l[2]:
                        k = slots[l,next(labels[l])]
                        odd.append(k)
                    else:
                        k = slots[l,0]
                    ids.append(k)
                necklaces.append(min(tuple(ids[j:]+ids[:j]) for j in range(len(ids))))
            sign = (-1)**sum(x>y for i,x in enumerate(odd) for y in odd[i+1:])
            factors[tuple(sorted(necklaces))] += sign
        recipes.append([(v,c) for v,c in factors.items() if c])
    count = len(basis)+12
    rng = np.random.default_rng(37+131*colours+sum((i+1)*(m+3*odd) for i,(m,odd) in enumerate(profile)))
    literal = np.zeros((count,len(words)),dtype=np.int64)
    for start in range(0,count,32):
        stop = min(count,start+32)
        fields = rng.integers(-1,2,size=(len(slots),stop-start,colours,colours),dtype=np.int64)
        fields[:,:,-1,-1] = -np.trace(fields[:,:,:-1,:-1],axis1=2,axis2=3)
        @cache
        def trace(tr):
            v = fields[tr[0]]
            for j in tr[1:]:
                v = v @ fields[j]
            return np.trace(v,axis1=1,axis2=2)
        bound = (colours*(colours-1))**len(content)
        if any(bound*sum(abs(c) for _,c in terms) >= 2**62 for terms in recipes):
            raise ArithmeticError("Polarized integer evaluation exceeds its exact accumulator")
        for j,terms in enumerate(recipes):
            for necklaces,c in terms:
                v = np.ones(stop-start,dtype=np.int64)
                for tr in necklaces:
                    v *= trace(tr)
                literal[start:stop,j] += c*v
        trace.cache_clear()
    prime = 1000033
    tested = literal[:,basis]
    rank = nmod_mat((tested%prime).tolist(),prime).rank() if basis else 0
    if rank != len(basis):
        raise ArithmeticError("The independently evaluated trace basis is singular")
    denominator = lcm(*(c.denominator for row in chart for c in row.values()))
    coordinates = np.zeros((len(basis),len(words)),dtype=np.int64)
    for i,row in enumerate(chart):
        for j,c in row.items():
            coordinates[j,i] = int(denominator*c)
    if basis:
        maximum = int(np.max(np.abs(literal)))
        limit = max(denominator,max(sum(abs(int(c)) for c in col) for col in coordinates.T))
        if maximum*limit >= 2**62:
            tested,coordinates,literal = tested.astype(object),coordinates.astype(object),literal.astype(object)
    if not np.array_equal(tested@coordinates,denominator*literal):
        raise ArithmeticError("A finite trace identity fails literal matrix-entry evaluation")
    return {"profile": profile, "formal": len(words), "finite": len(basis),
            "integer_assignments": count, "verified_trace_values": count*len(words)}
