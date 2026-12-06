"""Lift next-to-maximal native SU trace cochains through their full flavour interval."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"charge_fibre_discovery_20261205"))
from cochains import as_word
from pipeline import encoded, frame
from finite_primitives import finite_preimage, vanishes


def terms(raw):
    result=defaultdict(Fraction)
    for word,c in raw:
        result[as_word(word)]+=Fraction(c)
    return {w:c for w,c in result.items() if c}


def serialize(expr):
    return [[w,str(expr[w])] for w in sorted(expr)]


def add(left, right, scale=1):
    out = dict(left)
    for word,c in right.items():
        value = out.get(word,0)+scale*c
        if value:
            out[word] = value
        else:
            out.pop(word,None)
    return out


def validate(expr, weight):
    for word in expr:
        letters = [l for tr in word for l in tr]
        mu = (sum(a for a,b,t in letters),sum(b for a,b,t in letters),
              *(sum(i in t for a,b,t in letters) for i in range(3)))
        if mu!=tuple(weight) or len(letters)!=sum(weight)-1:
            raise ValueError("A cochain lies outside its native next-to-maximal grade")


def straightening(word):
    from fortuity.full.letters import Q_letter, is_ferm
    from su_trace_adapter_v1 import canonical_multi
    if any(a+b+len(t)!=1 for tr in word for a,b,t in tr):
        raise ValueError("Straightening requires maximal length")
    traces = [list(tr) for tr in word]
    primitive = Counter()
    sign = 1
    prefix = 0
    for k,tr in enumerate(traces):
        def split(i):
            left,right = tr[i:i+2]
            jet = (left[0]+right[0],left[1]+right[1],tuple(sorted(left[2]+right[2])))
            coeff, = [v for v,x,y in Q_letter(jet) if (x,y)==(left,right)]
            before = prefix+sum(is_ferm(x) for x in tr[:i])
            merged = tuple(tuple(t) if n!=k else tuple(tr[:i]+[jet]+tr[i+2:])
                           for n,t in enumerate(traces))
            orientation, target = canonical_multi(merged)
            if orientation:
                primitive[target] += sign*(-1)**before*coeff*orientation
        for j in range(1,len(tr)):
            i = j
            while i and tr[i-1]>tr[i]:
                split(i-1)
                if is_ferm(tr[i-1]) and is_ferm(tr[i]):
                    sign = -sign
                tr[i-1],tr[i] = tr[i],tr[i-1]
                i -= 1
        for i,(left,right) in enumerate(zip(tr,tr[1:])):
            if left==right and is_ferm(left):
                split(i)
                return {w:v for w,v in primitive.items() if v}, {}
        prefix += sum(is_ferm(l) for l in tr)
    orientation, sorted_word = canonical_multi(tuple(tuple(tr) for tr in traces))
    return {w:v for w,v in primitive.items() if v}, ({sorted_word:sign*orientation} if orientation else {})


def stable_split(expr):
    primitive,section = defaultdict(Fraction),defaultdict(Fraction)
    for w,c in expr.items():
        h,s = straightening(w)
        for v,x in h.items():
            primitive[v] += c*x
        for v,x in s.items():
            section[v] += c*x
    return ({w:c for w,c in primitive.items() if c},{w:c for w,c in section.items() if c})


def solve(colours, weight, lead, additions, directory):
    from su_trace_adapter_v1 import canonical, differential
    from su_quantum_integer_v1 import act, reference
    if colours<3 or len(weight)!=5 or min(weight)<0:
        raise ValueError("Supply an allowed SU group and five nonnegative degrees")
    cutoff = min(weight[2:])
    if set(additions)-set(range(1,cutoff+1)):
        raise ValueError("A homogeneous correction has no such native grade")
    directory.mkdir(parents=True,exist_ok=True)
    current = canonical(lead)
    validate(current,weight)
    if not vanishes(colours,differential(current)):
        raise ValueError("The leading representative has a nonzero finite classical variation")
    steps = []
    def record(order,grade,raw,q1_count,free_count):
        packet = encoded(serialize(raw))
        (directory/f"O{order}.json.gz").write_bytes(gzip.compress(packet,mtime=0))
        steps.append({"order":order,"weight":grade,"trace_monomials":len(raw),
                      "quantum_input_image_terms":q1_count,"supplied_homogeneous_terms":free_count,
                      "representative_sha256":sha256(packet).hexdigest()})
        print(order,len(raw),q1_count,flush=True)
    record(0,weight,current,0,0)
    for r in range(1,cutoff+1):
        grade = [weight[0]+r,weight[1]+r,*(k-r for k in weight[2:])]
        try:
            quantum = act(current,1,colours)
        except (OverflowError,AssertionError):
            quantum = reference(current,1,colours)
        image = canonical(quantum)
        primitive,section = stable_split(image)
        if section and not vanishes(colours,section):
            primitive = add(primitive,finite_preimage(colours,grade,section))
        chosen = canonical(additions.get(r,{}))
        validate(chosen,grade)
        if not vanishes(colours,differential(chosen)):
            raise ValueError("A supplied homogeneous correction is not classically closed")
        current = add(chosen,primitive,-1)
        validate(current,grade)
        if not vanishes(colours,add(differential(current),image)):
            raise ArithmeticError("Native substitution failed in a correction equation")
        record(r,grade,current,len(image),len(chosen))
    result={"colours":colours,"leading_degree":weight,"last_allowed_order":cutoff,"corrections":steps}
    (directory/"chain.json").write_bytes(encoded(result))
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    inputs=parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--source",type=Path)
    inputs.add_argument("--six-colour-singlet",action="store_true")
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    frame(args.repository)
    if args.six_colour_singlet:
        from singlet import source
        solve(6,[0,0,5,5,5],source(),{},args.out)
    else:
        request=json.loads(args.source.read_bytes())
        solve(request["colours"],request["weight"],terms(request["leading"]),
              {int(r):terms(poly) for r,poly in request.get("homogeneous",{}).items()},args.out)
