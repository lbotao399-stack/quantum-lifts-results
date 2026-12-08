"""Expand the four-epsilon fifth-page source in the native oriented multitrace basis."""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations, product


def source():
    from su_trace_adapter_v1 import canonical_multi
    from fortuity.full.words import canon_word
    scalar = tuple((0,0,(i,)) for i in range(3))
    fermion = tuple((0,0,tuple(i for i in range(3) if i!=j)) for j in range(3))
    epsilon = [(p,(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:]))
               for p in permutations(range(3))]
    tensors = Counter()
    for (i,s), (j,t), (k,u), (l,v) in product(epsilon,repeat=4):
        triple = tuple(sorted((i[0],j[0],k[0])))
        fourth = tuple(sorted((i[1],j[1],k[1],l[0])))
        for q in range(3):
            fifth = tuple(sorted((i[2],j[2],k[2],l[1],q)))
            tensors[triple,fourth,fifth,l[2],q] += s*t*u*v*(-1)**q

    @cache
    def polarize(indices):
        terms = Counter()
        different = set(permutations(indices))
        for p in different:
            sign, tr = canon_word(tuple(scalar[i] for i in p))
            terms[tr] += Fraction(sign,len(different))
        return tuple(terms.items())

    out = defaultdict(Fraction)
    for (a,b,c,i,j), coeff in tensors.items():
        if not coeff:
            continue
        for (tr,x),(sq,y),(fifth,z) in product(polarize(a),polarize(b),polarize(c)):
            sign, word = canonical_multi((tr,sq,fifth,(scalar[i],fermion[j])))
            if sign:
                out[word] += coeff*x*y*z*sign
    return {w:c for w,c in out.items() if c}
