"""Construct the complete SU(6) terminal classical map and the two fifth-page Cartan tests."""
import argparse
from collections import Counter
from functools import cache
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from math import factorial, prod
from pathlib import Path
import sys

from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"charge_fibre_discovery_20261205"))
from cochains import pivots
from filtered import columns, join, kernel, packed
from pipeline import encoded, frame


def parity(sequence):
    return (-1)**sum(a>b for i,a in enumerate(sequence) for b in sequence[i+1:])


def canonical_odd(traces):
    sign=1
    rotated=[]
    for tr in traces:
        n=len(tr)
        rotations=[(tr[k:]+tr[:k],(-1)**(k*(n-k))) for k in range(n)]
        least=min(word for word,_ in rotations)
        signs={s for word,s in rotations if word==least}
        if len(signs)>1:
            return 0,None
        sign *= signs.pop()
        rotated.append(least)
    odds=[t for t in rotated if len(t)%2]
    if len(odds)!=len(set(odds)):
        return 0,None
    return sign*parity(odds),tuple(sorted(rotated))


PLUS=(1,0,())
MINUS=(0,1,())
SPLITS={(2,0,()):((PLUS,PLUS),),(0,2,()):((MINUS,MINUS),),
        (1,1,()):((PLUS,MINUS),(MINUS,PLUS))}


def direct_q0(word):
    image=Counter()
    offset=0
    for k,tr in enumerate(word):
        for i,l in enumerate(tr):
            for replacement in SPLITS.get(l,()):
                sign,target=canonical_odd(word[:k]+(tr[:i]+replacement+tr[i+1:],)+word[k+1:])
                if sign:
                    image[target]+=sign*(-1)**(offset+i)
        offset+=len(tr)
    return {t:v for t,v in image.items() if v}


def terminal(repository, inventory, destination):
    manifest=frame(repository)
    from fortuity.full.words import multitraces_with_letters
    from su_trace_adapter_v1 import canonical_multi,differential
    if inventory["group"]!="SU(6)" or inventory["power"]!=5:
        raise ValueError("This native replay takes the registered six-colour fifth power")
    bases=[]
    for g in inventory["grades"][1:3]:
        words=[]
        for c in g["contents"]:
            letters=tuple((a,b,tuple(t)) for (a,b,t),m in c["letters"] for _ in range(m))
            sector=sorted(multitraces_with_letters(letters,len(letters)))
            if len(sector)!=c["dimension"]:
                raise ArithmeticError("Trace candidates do not saturate the independent finite-colour dimension")
            words.extend(sector)
        if len(words)!=len(set(words)):
            raise ValueError("Repeated trace")
        bases.append(words)
    source,target=bases
    indices={word:i for i,word in enumerate(target)}
    action=fmpq_mat(len(target),len(source))
    for j,word in enumerate(source):
        result=differential({word:1})
        if result!=direct_q0(word):
            raise ArithmeticError("Native Q0 disagrees with the direct signed letter replacement")
        for t,v in result.items():
            action[indices[t],j]=v
    sign,glueball=canonical_multi(((PLUS,MINUS),)*5)
    endpoint=fmpq_mat(len(target),1)
    endpoint[indices[glueball],0]=sign
    pivot=pivots(action)
    square=join(columns(action,pivot),endpoint)
    if square.nrows()!=square.ncols() or not square.det():
        raise ArithmeticError("Images and the glueball do not span the complete target")
    inverse=square.inv()
    homogeneous=kernel(action)
    free=sorted(set(range(len(source)))-set(pivot))
    if (action*homogeneous).rank() or homogeneous.rank()!=len(free):
        raise ArithmeticError("Incomplete predecessor freedom")
    integer_square=fmpq_mat(len(target),len(target))
    for i in range(len(target)):
        integer_square[i,i]=1
    if square*inverse!=integer_square or inverse*square!=integer_square:
        raise ArithmeticError("Target decomposition fails")
    data={"manifest_sha256":manifest,"source_words":source,"target_words":target,
          "differential":packed(action),"ordered_pivot_columns":pivot,"free_columns":free,
          "image_and_class_inverse":packed(inverse),"homogeneous":packed(homogeneous),
          "native_glueball":packed(endpoint),"determinant":str(square.det())}
    raw=encoded(data)
    destination.write_bytes(gzip.compress(raw,mtime=0))
    return {"input_sha256":manifest,"source":len(source),"target":len(target),"rank":len(pivot),
            "homogeneous":len(free),"all_original_action_entries":len(source)*len(target),
            "homogeneous_residuals":len(free)*len(target),"chart_sha256":sha256(raw).hexdigest(),
            "minor_with_glueball":str(square.det())}


def determinant(x,y,z):
    return (x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])
            +x[2]*(y[0]*z[1]-y[1]*z[0]))


def source_witness(repository):
    frame(repository)
    from su_trace_adapter_v1 import canonical_multi,differential
    phi=[(0,0,(i,)) for i in range(3)]
    psi=[((0,0,tuple(j for j in range(3) if i!=j)),(-1)**i) for i in range(3)]
    current=[]
    for i in range(3):
        for j,(letter,orientation) in enumerate(psi):
            s,w=canonical_multi(((phi[i],letter),))
            current.append(differential({w:orientation*s}))
            if i!=j and current[-1]:
                raise ArithmeticError("An off-diagonal graviton component fails closure")
    if not current[0] or not current[0]==current[4]==current[8]:
        raise ArithmeticError("The native three diagonal variations differ")
    x=[(1,0,0),(0,1,0),(0,0,1),(1,2,0),(-2,1,3),(0,-4,-4)]
    v=[(0,1,0),(0,0,0),(0,0,0),(0,0,0),(0,0,0),(0,-1,0)]
    if any(map(sum,zip(*x))) or any(map(sum,zip(*v))):
        raise ArithmeticError("Cartan fields must be traceless")
    bilinear=[[sum(xc[i]*vc[j] for xc,vc in zip(x,v)) for j in range(3)] for i in range(3)]
    def changed(z):
        return [sum(m*t for m,t in zip(row,z)) for row in bilinear]
    det_value=sum(determinant(a,b,c)**3*determinant(b,c,changed(c)) for a,b,c in product(x,repeat=3))
    @cache
    def scalar(indices):
        return sum(prod(vec[i] for i in indices) for vec in x)
    contractions=[(p,parity(p)) for p in permutations(range(3))]
    value=trace_part=0
    for ((i,s),(j,t),(k,u),(l,vsign)) in product(contractions,repeat=4):
        weight=s*t*u*vsign*scalar((i[0],j[0],k[0]))*scalar((i[1],j[1],k[1],l[0]))
        for q in range(3):
            times=weight*scalar(tuple(sorted((i[2],j[2],k[2],l[1],q))))
            value+=times*bilinear[l[2]][q]
            trace_part+=times*int(l[2]==q)
    if not value or det_value!=value or trace_part:
        raise ArithmeticError("The two flavour contractions or the traceless projection disagree")
    terms=[(i,j,1+int(i==j)) for i in range(5) for j in range(5)]
    # Independent exterior multiplication in the interleaved generator order.
    coeff={0:1}
    for _ in range(5):
        new=Counter()
        for mask,c in coeff.items():
            for i,j,h in terms:
                first,second=2*i,2*j+1
                bits=(1<<first)|(1<<second)
                if mask&bits:
                    continue
                swaps=(mask>>(first+1)).bit_count()+(mask>>(second+1)).bit_count()+int(first>second)
                new[mask|bits]+=(-1)**swaps*c*h
        coeff=new
    endpoint=coeff[(1<<10)-1]
    if endpoint!=factorial(5)*6:
        raise ArithmeticError("The exterior product disagrees with the Cartan determinant")
    return {"colour_scalar_diagonals":x,"colour_fermion_diagonals":v,
            "epsilon_terms":6**4*3,"source_cartan_coefficient":value,"source_trace_part":trace_part,
            "closed_off_diagonal_components":6,"equal_diagonal_variations":3,
            "target_cartan_coefficient":endpoint,"maximum_incoming_order":5}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("repository","inventory","chart","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    result={"terminal":terminal(args.repository,json.loads(args.inventory.read_bytes()),args.chart),
            "fifth_source":source_witness(args.repository)}
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["terminal"],result["fifth_source"]["source_cartan_coefficient"])
