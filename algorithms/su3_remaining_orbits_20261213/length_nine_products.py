"""Complete quadratic dressings of the inherited primitive at length nine.

This constructs closed native candidates, not proven nonzero cohomology.
Every inherited finite-colour residual and every product residual is retained.
"""
import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
import importlib.util
import json
from math import gcd, lcm
from pathlib import Path
import resource
import signal
import sys

PACKAGE=Path(__file__).resolve().parent
ROOT=PACKAGE.parents[1]
LITERAL=PACKAGE.parent/'su3_native_continuation_20261213'
sys.path.insert(0,str(LITERAL))
from closed_classes import load_inputs,add


def word(value):
    return tuple(tuple((a,b,len(t) if isinstance(t,list) else t) for a,b,t in trace) for trace in value)


def calculate():
    registration_path=PACKAGE/'LENGTH_NINE_PRODUCTS_REGISTRATION.json'
    registration=json.loads(registration_path.read_bytes())
    for name,expected in registration['input_sha256'].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==expected
    budget=registration['resources']
    resource.setrlimit(resource.RLIMIT_AS,(budget['address_space_bytes'],)*2)
    resource.setrlimit(resource.RLIMIT_CPU,(budget['cpu_seconds'],budget['cpu_seconds']+1))
    signal.alarm(budget['elapsed_seconds'])
    manifest,production,independent=load_inputs()
    seed_path=ROOT/registration['seed'];seed=json.loads(seed_path.read_bytes())
    review=json.loads((ROOT/registration['seed_review']).read_bytes())
    assert review['certificate_sha256']==sha256(seed_path.read_bytes()).hexdigest()
    assert seed['weight']==[5,5,0,0,0] and seed['length']==7 and seed['diagram']==[5,5]
    for name,expected in seed['input_sha256'].items():
        assert sha256((seed_path.parent/name).read_bytes()).hexdigest()==expected

    @cache
    def normalize(value):
        first=production.canon(value)
        assert first==independent.normalize(value)
        return first

    def canonical(poly):
        result=Counter()
        for value,coefficient in poly.items():
            sign,value=normalize(value)
            if sign:add(result,value,coefficient*sign)
        return dict(result)

    def combine(left,right,scale=1):
        result=Counter(left)
        for value,coefficient in right.items():add(result,value,scale*coefficient)
        return dict(result)

    def multiply(left,right):
        result=Counter()
        for first,x in left.items():
            for second,y in right.items():
                sign,value=normalize(first+second)
                if sign:add(result,value,sign*x*y)
        return dict(result)

    def act(poly,kind):
        result=Counter()
        for value,coefficient in poly.items():
            prefix=0
            for i,trace in enumerate(value):
                for j,(a,b,t) in enumerate(trace):
                    factor,changed=0,(a,b,t)
                    if kind=='raise' and b:changed,factor=(a+1,b-1,t),a+1
                    elif kind=='bar_minus' and not t and b:changed,factor=(a,b-1,1),1
                    if factor:
                        new=value[:i]+(trace[:j]+(changed,)+trace[j+1:],)+value[i+1:]
                        sign,new=normalize(new)
                        if sign:add(result,new,coefficient*factor*sign*(-1 if kind=='bar_minus' and prefix%2 else 1))
                    prefix+=1-t
        return dict(result)

    @cache
    def classical_word(value):
        first=production.differential(value,0)
        assert first==independent.derivative(value)
        return first

    def classical(poly):
        result=Counter()
        for value,coefficient in poly.items():
            for new,factor in classical_word(value).items():add(result,new,coefficient*factor)
        return dict(result)

    def primitive(poly):
        denominator=lcm(*(value.denominator if isinstance(value,Fraction) else 1 for value in poly.values()))
        result={value:int(coefficient*denominator) for value,coefficient in poly.items()}
        divisor=gcd(*result.values())
        if result[min(result)]<0:divisor=-divisor
        return {value:coefficient//divisor for value,coefficient in result.items()},str(Fraction(denominator,divisor))

    seed_trace,seed_scale=primitive(canonical({word(value):Fraction(coefficient) for value,coefficient in seed['trace']}))
    seed_classical,seed_raised=classical(seed_trace),act(seed_trace,'raise')
    assert len(seed_classical)==seed['unreduced_differential_terms']==review['cancelled_derivative_terms']
    quadratic_scalar=canonical({(((0,0,1),(1,0,0)),):1})
    quadratic_ghost=canonical({(((1,0,0),(0,1,0)),):1})
    assert not classical(quadratic_scalar) and not classical(quadratic_ghost)
    assert not act(quadratic_scalar,'raise') and not act(quadratic_ghost,'raise')
    raw=[multiply(seed_trace,quadratic_scalar),multiply(act(seed_trace,'bar_minus'),quadratic_ghost)]
    expected_classical=[multiply(seed_classical,quadratic_scalar),
                        {value:-coefficient for value,coefficient in multiply(act(seed_classical,'bar_minus'),quadratic_ghost).items()}]
    expected_raised=[multiply(seed_raised,quadratic_scalar),multiply(act(seed_raised,'bar_minus'),quadratic_ghost)]
    representatives=[];checks=[];residuals=[]
    for index,poly in enumerate(raw):
        differential,raised=classical(poly),act(poly,'raise')
        assert differential==expected_classical[index] and raised==expected_raised[index]
        for value in poly:
            assert sum(map(len,value))==9
            assert tuple(sum(letter[i] for trace in value for letter in trace) for i in range(3))==(6,5,1)
        normalized,scale=primitive(poly);representatives.append(normalized)
        residuals.append(dict(complete_raw_classical_residual=[[value,c] for value,c in sorted(differential.items())],
                              complete_raw_raising_residual=[[value,c] for value,c in sorted(raised.items())]))
        checks.append(dict(candidate=index+1,raw_trace_terms=len(poly),primitive_scale=scale,
                           raw_classical_residual_terms=len(differential),raw_raising_residual_terms=len(raised),
                           literal_classical_intertwining_residual_terms=0,literal_raising_intertwining_residual_terms=0,
                           closure_uses_complete_inherited_finite_colour_identity=True,
                           highest_claim_is_on_classical_cohomology=True))
    letters=sorted({letter for poly in representatives for value in poly for trace in value for letter in trace})
    indices={letter:i for i,letter in enumerate(letters)}
    native_path=ROOT/registration['native_letter_path']
    assert sha256(native_path.read_bytes()).hexdigest()==registration['native_letter_sha256']
    spec=importlib.util.spec_from_file_location('native_relative_letters_nine',native_path)
    native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)
    for a,b,t in letters:
        literal=Counter((coefficient,(left[0],left[1],len(left[2])),(right[0],right[1],len(right[2])))
                        for coefficient,left,right in native.Q_letter((a,b,tuple(range(t)))))
        assert literal==Counter(independent.native_splits((a,b,t)))
    for index,poly in enumerate(representatives):
        diagonal=Counter()
        for value,coefficient in poly.items():
            first=production.cartan(value,indices,0);second=independent.diagonal(value,indices)
            assert first=={mask*(2*len(letters)+1)+even+1:c for (mask,even),c in second.items()}
            for monomial,c in second.items():add(diagonal,monomial,coefficient*c)
        assert not diagonal
        checks[index]['complete_Cartan_terms']=len(diagonal)
    signal.alarm(0)
    return dict(schema='su3-length-nine-quadratic-product-candidates-v1',weight=[6,5,1,0,0],length=9,
                registration_sha256=sha256(registration_path.read_bytes()).hexdigest(),prior_inputs=manifest,
                seed_integer_scale=seed_scale,complete_seed_classical_residual=[[value,c] for value,c in sorted(seed_classical.items())],
                complete_seed_raising_residual=[[value,c] for value,c in sorted(seed_raised.items())],
                letters=letters,checks=checks,complete_product_residuals=residuals,
                representatives=[[[value,c] for value,c in sorted(poly.items())] for poly in representatives],
                status='complete_closed_candidates_nontriviality_undecided',
                incoming_image_test_completed=False,nonzero_class_claim=False,
                scope='Complete quadratic dressing component only. Products are closed modulo all inherited finite-colour identities; their classes are highest. No strict highest representatives or nonzero cohomology classes are claimed. Zero Cartan images supply no nontriviality certificate.',score_change=0)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    result=calculate();args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({key:result[key] for key in ('status','checks','incoming_image_test_completed','nonzero_class_claim')}))
