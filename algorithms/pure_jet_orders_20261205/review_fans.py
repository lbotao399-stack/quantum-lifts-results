"""Independently evaluate the fourth and fifth native trace actions with defining matrix units."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
import json
from math import factorial
from pathlib import Path
import sys

from flint import fmpz_mat
from fan_action import act_word,theta_rule
from fan_moments import moment
from review_fan_moments import direct,mixed_jets


def parity(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def test_word(n):
    from su_trace_adapter_v1 import canonical_multi
    letters=tuple((int(j==0),int(j==n),tuple(f for f in range(3) if j!=f)) for j in range(n+1))
    orientation,word=canonical_multi((letters+((1,0,()),),))
    if not orientation:
        raise ArithmeticError("Vanishing source trace")
    return word


@lru_cache(8192)
def berezin(theta):
    # No input flavour is left over on these test words. The coefficient of
    # the product of distinct Grassmann variables is the ordered determinant.
    n=len(theta)-1
    sites=[(k,f) for k,s in enumerate(theta) for f in s]
    incidence=[[int((k,f)==(j,g))-int((k,f)==(j+1,g)) for k,f in sites]
               for j in range(n) for g in range(3)]
    transpositions=sum((len(s)+1)*len(later) for j,s in enumerate(theta) for later in theta[j+1:])
    return (-1)**(len(sites)+transpositions)*int(fmpz_mat(incidence).det())


@lru_cache(16384)
def matrix_units(path,spectator,orientation,lengths):
    """Return every power of N in the ordered colour evaluation on E12,E23,E31."""
    n=len(path)-1
    units=((0,1),(1,2),(2,0))
    external=[units[i] for i in orientation]
    internal=[(3+2*i,4+2*i) for i in range(n)]
    matrices={path[0]:(internal[0],external[0]),path[-1]:(internal[-1][::-1],external[1])}
    for j in range(1,n):
        matrices[path[j]]=(internal[j-1][::-1],internal[j])
    answer=Counter()
    for bits in range(1<<(n+1)):
        trace=[None]*(n+2)
        trace[spectator]=(external[2],)
        for j,slot in enumerate(path):
            trace[slot]=matrices[slot][::-1] if (bits>>j)&1 else matrices[slot]
        parents=list(range(3+2*n))
        def find(i):
            while parents[i]!=i:
                parents[i]=parents[parents[i]]
                i=parents[i]
            return i
        offset=0
        for length in lengths:
            factors=[m for group in trace[offset:offset+length] for m in group]
            for (_,col),(row,_) in zip(factors,factors[1:]+factors[:1],strict=True):
                parents[find(col)]=find(row)
            offset+=length
        if len({find(i) for i in range(3)})==3:
            free=len({find(i) for i in range(3+2*n)})-3
            answer[free]+=(-1)**bits.bit_count()
    return {k:v for k,v in answer.items() if v}


def cycle(a,b,c):
    return (min((a,b,c),(b,c,a),(c,a,b)),)


def independent_word(word,n):
    letters=tuple(l for trace in word for l in trace)
    lengths=tuple(map(len,word))
    spectators=[i for i,l in enumerate(letters) if not l[2]]
    spectator,=spectators
    active=[i for i,l in enumerate(letters) if l[2]]
    if len(active)!=n+1 or sum(len(letters[i][2]) for i in active)!=3*n:
        raise ValueError("The check requires exactly one possible set of contracted inputs")
    normalization=Fraction((-1)**(n+1)*2**n,2*factorial(n)**3*(n+1))
    result=defaultdict(Counter)
    count=0
    for path in permutations(active):
        sets=tuple(letters[i][2] for i in path)
        integral=berezin(sets)
        if not integral:
            continue
        count+=1
        order=path+(spectator,)
        sign=parity([i for i in order if len(letters[i][2])%2==0])
        plus,=[j for j,i in enumerate(path) if letters[i][0]]
        minus,=[j for j,i in enumerate(path) if letters[i][1]]
        colours=[matrix_units(path,spectator,rotation,lengths) for rotation in ((0,1,2),(0,2,1))]
        for (a,b),v in mixed_jets(n,plus,minus).items():
            d,e,s=a+((),),b+((),),letters[spectator]
            for w,orientation,terms in ((cycle(d,e,s),1,colours[0]),(cycle(d,s,e),-1,colours[1])):
                for power,value in terms.items():
                    result[w][power]+=normalization*integral*sign*v*orientation*value
    clean={w:{k:v for k,v in p.items() if v} for w,p in result.items() if any(p.values())}
    return clean,count


def run(repository):
    here=Path(__file__).resolve().parent
    sys.path.insert(0,str(here.parent/"charge_fibre_discovery_20261205"))
    from pipeline import frame
    manifest=frame(repository)
    import su_quantum_integer_v1 as pinned
    sys.path.insert(0,str(repository/"algorithms/su3_j34_20261118/third_action_rules"))
    from qn_sp_bmn_exact import theta_rule as exterior_expansion
    from q3d_sp_exact import Q3d_multi
    theta_counts=[]
    all_sets=[s for j in range(4) for s in combinations(range(3),j)]
    for n in (1,2,3):
        checked=0
        for inputs in product(all_sets,repeat=n+1):
            if sorted(exterior_expansion(inputs))!=sorted(theta_rule(inputs)):
                raise ArithmeticError("Flavour signs differ from an explicit edge expansion")
            checked+=1
        theta_counts.append(checked)
    mixed_moments=[]
    for n in range(1,6):
        checked=0
        for i,j in product(range(n+1),repeat=2):
            for left,right in (((i,j),()),((i,),(j,)),((),(i,j))):
                a=tuple(left.count(k) for k in range(n+1))
                b=tuple(right.count(k) for k in range(n+1))
                if moment(a,b)!=direct(n,left,right):
                    raise ArithmeticError("Different exact integrations of the displaced kernel disagree")
                checked+=1
        for i in range(n+1):
            a=tuple(int(k==i) for k in range(n+1))
            zero=(0,)*(n+1)
            if (moment(a,zero)!=Fraction(2*(n+1-i),(n+1)*(n+2))
                    or moment(zero,a)!=Fraction(2*(i+1),(n+1)*(n+2))):
                raise ArithmeticError("First endpoint moment differs from its closed formula")
        mixed_moments.append(checked)
    lower=[]
    for n in (1,2,3):
        word=test_word(n)
        computed=act_word(word,n,3)
        reference=pinned.act({word:1},n,3) if n<3 else Q3d_multi(word,3,"SU",True)
        if computed!=reference or not computed:
            raise ArithmeticError("Expected a nonzero match with the archived action")
        lower.append({"order":n,"source":word,"nonzero_terms":len(computed)})
    higher=[]
    for n in (4,5):
        word=test_word(n)
        polynomials,paths=independent_word(word,n)
        counts={}
        for colours in (3,4,6):
            direct_values={w:sum(v*colours**k for k,v in coeffs.items()) for w,coeffs in polynomials.items()}
            direct_values={w:v for w,v in direct_values.items() if v}
            native=act_word(word,n,colours)
            if native!=direct_values:
                raise ArithmeticError(f"Complete ordered colour and jet checks differ at order {n}")
            counts[colours]=len(native)
        test=cycle((0,n+1,()),(1,0,()),(n+1,0,()))
        result=[{"trace":w,"powers_of_N":[[k,str(v)] for k,v in sorted(p.items())]} for w,p in sorted(polynomials.items())]
        higher.append({"order":n,"source":word,"ordered_paths":paths,"terms_by_rank":counts,
                       "selected_trace":test,"selected_polynomial":[[k,str(v)] for k,v in sorted(polynomials[test].items())],
                       "native_polynomial":result})
    return {"native_manifest":manifest,"flavour_arrays_checked":theta_counts,"second_moments_checked":mixed_moments,
            "lower_actions":lower,"higher_actions":higher}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    a.out.write_text(json.dumps(run(a.repository.resolve()),indent=2)+"\n")
