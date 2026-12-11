"""Independent colour-edge replay of a complete frame and its closed trace."""
import argparse
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import resource
import sys
import time

from flint import fmpq,nmod_mat

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
from review_cochain_dimensions import colour,permutations_by_type,subtypes,alternant,shapes,squared_type
from edge_coefficients import coefficients
from review_cartan import PureCartanCheck


def word(value):
    return tuple(tuple((a,b,tuple(theta)) for a,b,theta in trace) for trace in value)


def canonical(traces):
    answer=[];sign=1
    for trace in traces:
        if len(trace)<2:
            return 0,None
        rotations=[(trace[k:]+trace[:k],(-1)**(k*(len(trace)-1))) for k in range(len(trace))]
        best=min(value for value,_ in rotations)
        signs={phase for value,phase in rotations if value==best}
        if len(signs)!=1:
            return 0,None
        answer.append(best);sign*=signs.pop()
    odd=[trace for trace in answer if len(trace)%2]
    if len(set(odd))!=len(odd):
        return 0,None
    sign*=(-1)**sum(left>right for i,left in enumerate(odd) for right in odd[i+1:])
    return sign,tuple(sorted(answer))


def action(expression,which):
    result=Counter()
    for traces,coefficient in expression.items():
        if which=="reverse":
            phase=(-1)**sum(len(trace)+len(trace)*(len(trace)-1)//2 for trace in traces)
            sign,key=canonical(tuple(trace[::-1] for trace in traces))
            if sign:result[key]+=coefficient*phase*sign
            continue
        offset=0
        for t,trace in enumerate(traces):
            for p,(a,b,theta) in enumerate(trace):
                if theta:raise ValueError("The pure-dotted reviewer received a theta letter")
                changes=[]
                if which=="raise" and b:
                    changes.append(((a+1,b-1,()),None,a+1))
                elif which=="differential":
                    for u in range(a+1):
                        for v in range(b+1):
                            if (u or v) and (u,v)!=(a,b):
                                changes.append(((u,v,()),(a-u,b-v,()),(-1)**(offset+p)))
                for left,right,factor in changes:
                    insertion=(left,) if right is None else (left,right)
                    changed=trace[:p]+insertion+trace[p+1:]
                    sign,key=canonical(traces[:t]+(changed,)+traces[t+1:])
                    if sign:result[key]+=coefficient*factor*sign
            offset+=len(trace)
    return {key:value for key,value in result.items() if value}


@cache
def reviewed_colour(colours,cycles):
    if colours==0 or colours>=sum(cycles):
        return colour(0,cycles)
    ordinary=transpose=0
    squared=squared_type(cycles)
    for padded in shapes(sum(cycles),colours,sum(cycles)):
        diagram=tuple(value for value in padded if value)
        transposed=tuple(sum(value>j for value in diagram) for j in range(diagram[0]))
        if len(transposed)<len(diagram):diagram=transposed
        ordinary+=alternant(diagram,cycles)**2
        transpose+=alternant(diagram,squared)
    for smaller,count in subtypes(cycles).items():
        if smaller!=cycles:
            first,second=reviewed_colour(colours,smaller)
            ordinary-=count*first;transpose-=count*second
    return ordinary,transpose


@cache
def one_variable(cycles,degree):
    if degree<0:return 0
    if not cycles:return int(degree==0)
    first,*rest=cycles
    return sum(one_variable(tuple(rest),degree-j) for j in range(0,degree+1,first))


def character(colours,shape,length):
    total=0
    for cycles,size in permutations_by_type(length).items():
        ordinary,transposed=reviewed_colour(colours,cycles)
        def letters(a,b):
            return sum(count*(-1)**(len(cycles)-len(kept)) * one_variable(kept,a)*one_variable(kept,b)
                       for kept,count in subtypes(cycles).items())
        a,b=shape
        total+=size*(-1)**(length-len(cycles))*(letters(a,b)-letters(a+1,b-1))*(ordinary-(-1)**length*transposed)
    value,remainder=divmod(total,2*factorial(length))
    if remainder or value<0:raise ArithmeticError("Independent character is not a nonnegative integer")
    return value


def evaluate(expressions,functionals,colours):
    by_content=defaultdict(dict)
    for column,expression in enumerate(expressions):
        for trace,value in expression.items():
            content=tuple(sorted(letter for item in trace for letter in item))
            by_content[content].setdefault(trace,{})[column]=value
    rows=defaultdict(list)
    for number,(content,monomial) in enumerate(functionals):
        key=tuple((a,b,tuple(theta)) for a,b,theta in content)
        rows[key].append((number,monomial))
    result=[[0]*len(expressions) for _ in functionals]
    for content,terms in by_content.items():
        if content not in rows:continue
        labels=sorted(set(content));indices={letter:i for i,letter in enumerate(labels)}
        shape=tuple((True,content.count(letter)) for letter in labels)
        words=sorted(terms)
        named=[tuple(tuple(indices[letter] for letter in trace) for trace in item) for item in words]
        values=coefficients(colours,shape,named,[point for _,point in rows[content]])
        for row,(number,_) in enumerate(rows[content]):
            for j,trace in enumerate(words):
                if entry:=int(values[row,j]):
                    for column,coefficient in terms[trace].items():
                        result[number][column]+=entry*coefficient
        print(json.dumps(dict(stage="independent coefficient replay",content=[(a,b) for a,b,_ in content],
                              coordinates=len(rows[content]),words=len(words))),flush=True)
    return result


def run(frame_path,cycle_path=None):
    wall,cpu=time.monotonic_ns(),time.process_time_ns()
    frame=json.loads(frame_path.read_bytes())
    if frame["schema"]!="complete-native-pure-dotted-frame-v1":raise ValueError("Wrong complete frame format")
    n=frame["colours"];shape=tuple(frame["shape"]);length=frame["length"]
    stable,finite=(character(colours,shape,length) for colours in (0,n))
    if (stable,finite)!=(frame["complete_stable_dimension"],frame["complete_finite_dimension"]):
        raise ArithmeticError("Independent finite or stable characters differ")
    basis=[{word(trace):int(value) for trace,value in row} for row in frame["stable_basis"]]
    for expression,encoded in zip(basis,frame["stable_basis"],strict=True):
        if len(expression)!=len(encoded) or not expression or not all(expression.values()):
            raise ValueError("A complete native basis column has duplicate or zero terms")
        if any(len([letter for trace in item for letter in trace])!=length for item in expression):
            raise ArithmeticError("An incomplete native length was substituted")
        for item in expression:
            letters=[letter for trace in item for letter in trace]
            if any(theta for _,_,theta in letters) or tuple(sum(letter[k] for letter in letters) for k in (0,1))!=shape:
                raise ArithmeticError("A complete native basis column has a different charge")
        if action(expression,"raise") or action(expression,"reverse")!={key:-value for key,value in expression.items()}:
            raise ArithmeticError("Independent native symmetry equations failed")
    literal_words=sorted({key for row in basis for key in row})
    formal=nmod_mat([[row.get(key,0) for key in literal_words] for row in basis],1000003)
    if formal.rank()!=stable or len(basis)!=stable:
        raise ArithmeticError("The literal complete stable basis is not independent")
    values=evaluate(basis,frame["coefficient_functionals"],n)
    if values!=frame["complete_integer_frame"]:
        raise ArithmeticError("Independent exact native frame coefficients differ")
    selected=frame["selected_columns"]
    if len(set(selected))!=finite or len(values)!=finite:
        raise ArithmeticError("The complete finite minor has an incorrect size")
    determinants=[]
    for prime in (1000003,1000033):
        determinant=int(nmod_mat([[row[column] for column in selected] for row in values],prime).det())
        if determinant!=int(frame["determinant"])%prime:
            raise ArithmeticError("The independent finite determinant differs")
        determinants.append(dict(prime=prime,determinant=determinant))
    if not determinants[0]["determinant"]:
        raise ArithmeticError("The complete finite frame is singular")
    cycle_result=None
    if cycle_path:
        cycle=json.loads(cycle_path.read_bytes())
        if cycle["target_frame_sha256"]!=sha256(frame_path.read_bytes()).hexdigest():
            raise ValueError("The cycle does not use the authenticated target frame")
        if (cycle["colours"],tuple(cycle["shape"]),cycle["length"],cycle["parity"])!=(n,shape,length-1,-1):
            raise ValueError("The full native cycle and target charge, length or colour differ")
        expression={word(trace):fmpq(value) for trace,value in cycle["trace"]}
        if len(expression)!=len(cycle["trace"]) or not expression or not all(expression.values()):
            raise ValueError("The full native cycle has duplicate or zero terms")
        for item in expression:
            letters=[letter for trace in item for letter in trace]
            if len(letters)!=length-1 or any(theta for _,_,theta in letters) or tuple(sum(letter[k] for letter in letters) for k in (0,1))!=shape:
                raise ValueError("The native cycle has a different charge or length")
        if action(expression,"raise") or action(expression,"reverse")!={key:-value for key,value in expression.items()}:
            raise ArithmeticError("Independent cycle symmetry equations failed")
        derivative=action(expression,"differential")
        if len(derivative)!=cycle["literal_differential_terms"] or action(derivative,"differential"):
            raise ArithmeticError("Independent differential or full nilpotence differs")
        checked=evaluate([derivative],frame["coefficient_functionals"],n)
        if any(row[0] for row in checked):raise ArithmeticError("The native cycle is not closed over the rationals")
        # A separate literal exterior-coordinate calculation checks the full Cartan polynomial.
        weight=(*shape,0,0,0)
        diagonal=PureCartanCheck(n,shape)
        polynomial=diagonal.polynomial(expression.items())
        expected={diagonal.monomial(key,(1+sum(weight)).bit_length(),cycle["length"]):fmpq(value)
                  for key,value in cycle["Cartan_coefficients"]}
        if not polynomial or polynomial!=expected:
            raise ArithmeticError("The independent Cartan coefficient polynomial differs")
        cycle_result=dict(cycle_sha256=sha256(cycle_path.read_bytes()).hexdigest(),
            source_length=cycle["length"],trace_terms=len(expression),
            literal_derivative_terms=len(derivative),Cartan_coefficients=len(polynomial),
            all_exact_target_coefficients_zero=True,
            score_claim=0,remaining="Complete primitive and known-family quotient, prospective resource trial, and its declared quantum conclusion")
    return dict(schema="independent-complete-native-frame-review-v1",passed=True,
        frame_sha256=sha256(frame_path.read_bytes()).hexdigest(),colours=n,shape=shape,length=length,
        stable_dimension=stable,finite_dimension=finite,complete_integer_coordinates=len(values)*len(basis),
        literal_stable_coordinate_columns=len(literal_words),determinants=determinants,cycle=cycle_result,
        wall_ns=time.monotonic_ns()-wall,processor_ns=time.process_time_ns()-cpu,
        peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frame",type=Path,required=True)
    parser.add_argument("--cycle",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    args.out.write_text(json.dumps(run(args.frame,args.cycle),indent=2)+"\n")
