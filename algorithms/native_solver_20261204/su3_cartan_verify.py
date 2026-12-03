"""Independent bounded-monomial DP for EVERY entry of the Cartan minor.

This checker does not import the construction algebra or su3_cartan.py.
It propagates exterior masks and bounded commuting exponents, one letter
position at a time. No global monomial canonicalizer is shared.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import lcm
from pathlib import Path
import argparse
import gzip
import hashlib
import json
import time

from flint import fmpz_mat


def read(path):
    path=Path(path)
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_text())


def verify(directory):
    directory=Path(directory);started=time.monotonic()
    basis=read(directory/'basis.json.gz');generator=read(directory/'generator.json.gz')
    certificate=read(directory/'cartan_injectivity.json')
    letters=basis['letters'];words=[tuple(tuple(t) for t in w) for w in basis['words']]
    source=basis['cochains']['7'];polynomials=[]
    for recipe in generator['stable_products']:
        result=Counter()
        for i,n,d in recipe:
            for j,a,b in source[i]:result[j]+=Fraction(n,d)*Fraction(a,b)
        polynomials.append({j:c for j,c in result.items() if c})
    polynomials.append({j:Fraction(n,d) for j,n,d in generator['full_polynomial']})
    integers=[]
    for index in certificate['selected_closed_columns']:
        value=polynomials[index];denominator=lcm(*(c.denominator for c in value.values()))
        assert denominator==certificate['cleared_denominators'][index]
        integers.append({j:int(c*denominator) for j,c in value.items()})
    required=sorted({j for row in integers for j in row})
    actual=[[0]*len(certificate['selected_monomials']) for _ in integers]
    for column,monomial in enumerate(certificate['selected_monomials']):
        count=Counter(monomial)
        fermions=sorted(v for v in count if letters[v//2][2].bit_count()%2==0)
        assert all(count[v]==1 for v in fermions)
        bosons=sorted(set(count)-set(fermions));limits=tuple(count[v] for v in bosons)
        odd_index={v:i for i,v in enumerate(fermions)};even_index={v:i for i,v in enumerate(bosons)}
        zero=(0,(0,)*len(bosons));goal=((1<<len(fermions))-1,limits)

        def append(state,variable):
            mask,exponents=state
            if variable in odd_index:
                bit=odd_index[variable]
                if mask&(1<<bit):return None,0
                sign=(-1)**((mask>>(bit+1)).bit_count())
                return (mask|(1<<bit),exponents),sign
            if variable in even_index:
                slot=even_index[variable]
                if exponents[slot]==limits[slot]:return None,0
                changed=list(exponents);changed[slot]+=1
                return (mask,tuple(changed)),1
            return None,0

        @lru_cache(None)
        def trace(sequence):
            result=Counter()
            for colour in (0,1,2):
                current={zero:1}
                for letter in sequence:
                    following=Counter()
                    variables=(2*letter+colour,) if colour<2 else (2*letter,2*letter+1)
                    for state,coefficient in current.items():
                        for variable in variables:
                            changed,sign=append(state,variable)
                            if sign:following[changed]+=coefficient*sign*(-1 if colour==2 else 1)
                    current={state:c for state,c in following.items() if c}
                result.update(current)
            return {state:c for state,c in result.items() if c}

        def multiply(left,right):
            result=Counter()
            for (mask,a),c in left.items():
                for (other,b),d in right.items():
                    if mask&other:continue
                    exponents=tuple(x+y for x,y in zip(a,b))
                    if any(x>limit for x,limit in zip(exponents,limits)):continue
                    inversions=sum((mask>>(j+1)).bit_count() for j in range(len(fermions)) if other&(1<<j))
                    result[mask|other,exponents]+=c*d*(-1)**inversions
            return {state:c for state,c in result.items() if c}

        values={}
        for j in required:
            current={zero:1}
            for sequence in words[j]:current=multiply(current,trace(sequence))
            values[j]=current.get(goal,0)
        for i,row in enumerate(integers):actual[i][column]=sum(c*values[j] for j,c in row.items())
    assert actual==certificate['integral_minor']
    determinant=int(fmpz_mat(actual).det())
    assert str(determinant)==certificate['integer_determinant'] and determinant
    dimension=generator['summary']['cohomology']
    assert len(actual)==dimension==certificate['complete_middle_cohomology']==certificate['Cartan_image_rank']
    assert len(actual[0])==dimension
    result=dict(passed=True,independent_complete_Cartan_minor=True,entries_verified=dimension**2,
                characteristic_zero_rank=dimension,integer_determinant=str(determinant),
                native_coefficient_definition='Independent bounded-exponent/exterior-mask trace DP on diag(x,y,-x-y)',
                input_sha256={name:hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in ('basis.json.gz','generator.json.gz','cartan_injectivity.json')},
                seconds=time.monotonic()-started)
    (directory/'cartan_independent_verification.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory',type=Path)
    args=parser.parse_args();print(json.dumps(verify(args.directory),indent=2))
