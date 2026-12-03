"""Compute every N-coefficient of the corner source's full stable first image.

The target basis is the complete quotient by native adjacent classical
supercommutators, not evaluation on a finite physical Cartan subalgebra.
The native words() ordering is reproduced so the SO11 archived full first
image can be compared coefficient by coefficient.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product, permutations
from math import factorial
import argparse
import json
from pathlib import Path
import verify as local


@lru_cache(None)
def generators(weight):
    return tuple(sorted((g for g in product(*(range(min(v,1)+1) if i<2 else range(v+1)
                                              for i,v in enumerate(weight)))
                         if sum(g)>0 and sum(g)%2==0), key=lambda g:(sum(g),g)))


def words(weight):
    gen=generators(weight)
    def each(rem,start):
        if not any(rem):
            yield ()
            return
        for i in range(start,len(gen)):
            g=gen[i]
            rest=tuple(a-b for a,b in zip(rem,g))
            if min(rest)<0:
                continue
            for tail in each(rest,i+(g[0]+g[1])%2):
                yield (g,)+tail
    return tuple(each(weight,0))


def ext_sign(left,right):
    return (-1)**sum((left>>(i+1)).bit_count() for i in range(8) if right&(1<<i))


class FullSlope:
    def __init__(self,order):
        self.order=order
        self.qterms=[]
        for g in generators((1,1,2,2,2)):
            if sum(g)!=2:
                continue
            raw=tuple(letter for letter,n in zip((3,4,0,1,2),g) for _ in range(n))
            orientation,canonical=local.canonical_trace(raw)
            if not orientation:
                continue
            f=g[0]+g[1]
            colours=(g[0]<<6)|(g[1]<<7)
            for (mask,degree,doubles),value in local.trace_polynomial(canonical).items():
                if doubles:
                    continue
                coefficient=-2*orientation*value*(-1)**(f*(f-1)//2)
                assert coefficient.denominator==1
                self.qterms.append((mask|colours,degree,g[2:],int(coefficient)))
        self.det=[]
        for p in permutations(range(3)):
            degree=[0]*9
            for i,j in enumerate(p):
                degree[3*i+j]=1
            self.det.append((0,tuple(degree),local.permutation_sign(p)))

    def admissible(self,degree):
        return all(sum(degree[3*i:3*i+3])<=self.order for i in range(3)) and all(
            sum(degree[j::3])<=self.order for j in range(3))

    @lru_cache(None)
    def commuting_trace(self,weight):
        length=sum(weight)
        assert length>0 and length%2==0
        wanted_colours=(weight[0]<<6)|(weight[1]<<7)
        terms=[t for t in self.qterms if not (t[0]&192)&~wanted_colours and
               all(a<=b for a,b in zip(t[2],weight[2:]))]
        states={(0,local.ZERO,(0,0,0)):1}
        for _ in range(length//2):
            following=Counter()
            for (m,x,g),a in states.items():
                for n,y,h,b in terms:
                    if m&n:
                        continue
                    colour=tuple(i+j for i,j in zip(g,h))
                    if any(i>j for i,j in zip(colour,weight[2:])):
                        continue
                    degree=tuple(i+j for i,j in zip(x,y))
                    if not self.admissible(degree):
                        continue
                    following[m|n,degree,colour]+=a*b*ext_sign(m,n)
            states={k:v for k,v in following.items() if v}
        answer=Counter()
        f=weight[0]+weight[1]
        factor=Fraction(-(-1)**(f*(f-1)//2),length)
        for (mask,degree,colour),value in states.items():
            if mask&192==wanted_colours and colour==weight[2:]:
                answer[mask&63,degree]+=factor*value
        return {key:value for key,value in answer.items() if value}

    def multiply(self,left,right):
        result=Counter()
        for (m,x),a in left.items():
            for (n,y),b in right.items():
                if m&n:
                    continue
                degree=tuple(i+j for i,j in zip(x,y))
                if self.admissible(degree):
                    result[m|n,degree]+=a*b*local.exterior_sign(m,n)
        return {key:value for key,value in result.items() if value}

    @lru_cache(None)
    def spectator_product(self,spectators):
        if not spectators:
            return {(0,local.ZERO):Fraction(1)}
        return self.multiply(self.spectator_product(spectators[:-1]),self.commuting_trace(spectators[-1]))

    @lru_cache(None)
    def active_n_polynomial(self,scalar_weight):
        """The cyclic N-contraction is 2 det(X) times q(X)^(degree/2).

        verify_active_identity() separately compares this identity with every
        native cyclic/reversal word relevant to marker order three.
        """
        length=sum(scalar_weight)
        if length:
            q={key:-length*value for key,value in self.commuting_trace((0,0)+scalar_weight).items()}
        else:
            q={(0,local.ZERO):Fraction(1)}
        determinant={(mask,degree):Fraction(2*value) for mask,degree,value in self.det}
        return self.multiply(determinant,q)

    def coordinate(self,word):
        result=Fraction()
        for active in sorted(set(word)):
            if active[:2]!=(1,1):
                continue
            spectators=list(word)
            spectators.remove(active)
            polynomial=self.multiply(self.spectator_product(tuple(spectators)),self.active_n_polynomial(active[2:]))
            denominator=1
            for multiplicity in Counter(spectators).values():
                denominator*=factorial(multiplicity)
            value=sum((coefficient*local.determinant_functional(self.order,degree)
                       for (mask,degree),coefficient in polynomial.items() if mask==63),Fraction())
            result-=value/denominator
        return result


def active_slope(word):
    """N coefficient from two elementary skew generators per outside colour.

    The commutator can return to the occupied plane only when the active
    letters are cyclically adjacent.  A two-letter trace has both return
    paths, hence its extra factor two.  All remaining letters are scalars.
    """
    from itertools import combinations
    total=Fraction()
    for primitive,coefficient in local.odd_trace_scalar_primitives(word).items():
        for i,j in combinations(range(len(primitive)),2):
            if j-i not in (1,len(primitive)-1):
                continue
            left,right=primitive[i],primitive[j]
            fermion=left if isinstance(left,tuple) else right if isinstance(right,tuple) else None
            scalar=right if isinstance(left,tuple) else left
            if fermion is None or isinstance(scalar,tuple) or scalar>=3 or scalar in fermion:
                continue
            pair=-local.permutation_sign(fermion+(scalar,))
            total+=coefficient*2*pair*(-2 if len(primitive)==2 else -1)
    return total


def verify_active_identity(engine):
    records=[]
    for scalar in product(range(engine.order),repeat=3):
        if sum(scalar)%2:
            continue
        counts=tuple(n+1 for n in scalar)
        letters=tuple(i for i,n in enumerate(counts) for _ in range(n))
        polynomial=Counter()
        for word in local.orientations(letters):
            coefficient=active_slope(word)
            if coefficient:
                for (mask,degree,doubles),value in local.trace_polynomial(word).items():
                    assert mask==0 and doubles==0
                    if engine.admissible(degree):
                        polynomial[mask,degree]+=coefficient*value
        actual={k:v for k,v in polynomial.items() if v}
        expected=engine.active_n_polynomial(scalar)
        assert actual==expected,(scalar,actual,expected)
        records.append({"scalar_target":scalar,"monomials":len(actual)})
    return records


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=3)
    parser.add_argument('--known-so11',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--verify-active',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise SystemExit('Assertions are required.')
    engine=FullSlope(args.order)
    controls=verify_active_identity(engine) if args.verify_active else []
    basis=words((4,4)+(args.order-1,)*3)
    coefficients=[]
    for i,word in enumerate(basis):
        coefficients.append(str(engine.coordinate(word)))
        if i%25==0:
            print(i,len(basis),flush=True)
    record={"marker_order":args.order,"basis_size":len(basis),"basis":basis,
            "N_coefficients":coefficients,"active_identity_controls":controls,
            "scope":"Complete stable first-jet quotient coordinates; N-independent intercept is a separate input."}
    if args.known_so11:
        old=json.loads(args.known_so11.read_text())
        assert args.order==3 and len(old['first_trace'])==len(coefficients)
        at14=[Fraction(a)+3*Fraction(b) for a,b in zip(old['first_trace'],coefficients)]
        record['SO14_from_SO11']=[str(x) for x in at14]
        record['SO14_nonzero_coordinates']=sum(x!=0 for x in at14)
    args.out.write_text(json.dumps(record,indent=2)+'\n')
    print('complete',len(basis),record.get('SO14_nonzero_coordinates'),flush=True)


if __name__=='__main__':
    main()
