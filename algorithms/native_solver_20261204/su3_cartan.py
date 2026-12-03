"""Fresh exact Cartan injectivity on the COMPLETE SU3 middle cohomology.

This closes the opposite-colour-parity proper-factor channels. Each native
letter restricts to diag(x,y,-x-y), with odd variables anticommuting. Every
coefficient is obtained by literal expansion, not an archived Cartan minor.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import lcm
from pathlib import Path
import argparse
import gzip
import json
import time

from flint import nmod_mat, fmpz_mat
import su3_optimized as fast
import su3_solve


def run(directory):
    directory=Path(directory);started=time.monotonic()
    read=lambda name:json.loads(gzip.decompress((directory/name).read_bytes()))
    basis=read('basis.json.gz');generator=read('generator.json.gz')
    letters=basis['letters'];words=[tuple(tuple(trace) for trace in word) for word in basis['words']]
    odd=lambda variable:letters[variable//2][2].bit_count()%2==0

    @lru_cache(maxsize=150000)
    def canonical(variables):
        fermions=[v for v in variables if odd(v)]
        if len(set(fermions))<len(fermions):return 0,()
        sign=(-1)**sum(a>b for i,a in enumerate(fermions) for b in fermions[i+1:])
        return sign,tuple(sorted(variables))

    def multiply(left,right):
        result=Counter()
        for a,c in left.items():
            for b,d in right.items():
                sign,word=canonical(a+b)
                if sign:result[word]+=c*d*sign
        return {word:c for word,c in result.items() if c}

    @lru_cache(None)
    def trace(values):
        result=Counter()
        for colour in (0,1):
            sign,word=canonical(tuple(2*j+colour for j in values))
            if sign:result[word]+=sign
        third={():1}
        for j in values:third=multiply(third,{(2*j,):-1,(2*j+1,):-1})
        result.update(third)
        return {word:c for word,c in result.items() if c}

    @lru_cache(maxsize=50000)
    def multi(value):
        result={():1}
        for tr in value:result=multiply(result,trace(tr))
        return result

    def evaluate(polynomial):
        result=Counter()
        denominator=lcm(*(d for j,n,d in polynomial))
        for j,n,d in polynomial:
            for word,c in multi(words[j]).items():result[word]+=n*(denominator//d)*c
        return {word:c for word,c in result.items() if c},denominator

    # Construct the printed products in the complete stable source basis.
    source=basis['cochains']['7'];polynomials=[]
    for recipe in generator['stable_products']:
        result=Counter()
        for i,n,d in recipe:
            for j,a,b in source[i]:result[j]+=Fraction(n,d)*Fraction(a,b)
        polynomials.append(su3_solve.entries({j:c for j,c in result.items() if c}))
    polynomials.append(generator['full_polynomial'])
    images=[];denominators=[]
    for i,value in enumerate(polynomials):
        image,denominator=evaluate(value);images.append(image);denominators.append(denominator)
        if i%20==0:fast.log(stage='full_Cartan_coefficients',done=i+1,total=len(polynomials),terms=len(image))
    monomials=sorted({word for image in images for word in image});ids={word:i for i,word in enumerate(monomials)}
    matrix=nmod_mat(len(images),len(monomials),fast.frame.PRIME)
    for i,image in enumerate(images):
        for word,c in image.items():matrix[i,ids[word]]=c%fast.frame.PRIME
    selected_rows=fast.frame.pivots(matrix.transpose());selected_columns=fast.frame.pivots(matrix)
    assert len(selected_rows)==len(selected_columns)==generator['summary']['cohomology']
    minor=[[images[i].get(monomials[j],0) for j in selected_columns] for i in selected_rows]
    determinant=int(fmpz_mat(minor).det());assert determinant
    # Every full native cohomology class is spanned by these cycles modulo
    # incoming boundaries, already certified in the complete quotient.
    result=dict(passed=True,complete_middle_cohomology=generator['summary']['cohomology'],
                Cartan_image_rank=len(selected_rows),native_closed_columns=len(images),
                Cartan_monomials=len(monomials),selected_closed_columns=selected_rows,
                selected_monomials=[list(monomials[j]) for j in selected_columns],
                integral_minor=minor,integer_determinant=str(determinant),cleared_denominators=denominators,
                native_letter_definition='diag(x_letter,y_letter,-x_letter-y_letter); odd generators anticommute',
                complete_cohomology_injective=True,
                proper_product_opposite_parity_rule='On diagonal letters charge conjugation is (-1)^length. Any factor of the opposite parity has zero Cartan image. Its closed product in the complete target is therefore a boundary by injectivity.',
                no_archived_Cartan_inputs=True,seconds=time.monotonic()-started)
    su3_solve.save(directory/'cartan_injectivity.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('directory',type=Path)
    args=parser.parse_args();result=run(args.directory)
    print(json.dumps({k:v for k,v in result.items() if k not in ('integral_minor','selected_monomials','cleared_denominators')}),flush=True)
