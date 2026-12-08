"""Check the finite trace using antisymmetrizers and the stable maps by literal letter splitting."""
import argparse
from collections import Counter
import json
from pathlib import Path

from flint import fmpq, nmod_mat

from low_levels import native
from cochains import as_word
from degree_ten_census import digest, read
from graded_column import TraceSpace, combine
from review import classical
from review_cartan_dressings import CoordinateCheck
from review_cartan_target_ranks import check_minor, dimensions
from review_schur_census import coefficients


def review(repository, data, path):
    su = native(repository)
    r = read(path)
    w = tuple(r["weight"])
    if ((r["colours"],w,r["degree"],r["length"],r["parity"],r["prime"]) !=
            (3,(5,5,0,0,0),10,7,-1,1000003) or any(digest(data/f)!=v for f,v in r["input_sha256"].items())):
        raise ValueError("Unexpected trace, source or coefficient field")
    chars = data/"su3-cochains.csv.gz"
    dy = dimensions(chars,3,w)
    chain = {y:TraceSpace(su,3,w,y,[dy[y,p] for p in (-1,1)],"antisymmetrizer") for y in (6,7,8)}
    trace = {as_word(word):fmpq(c) for word,c in r["trace"]}
    if (not trace or len(trace)!=len(r["trace"]) or any(word not in chain[7].index or not c for word,c in trace.items())):
        raise ValueError("An archived term is outside the native trace frame")
    conjugated = Counter()
    literal = Counter()
    for word,c in trace.items():
        sign,v = su.conjugate_word(word)
        conjugated[v] += sign*c
        for v,factor in classical(word).items():
            literal[v] += c*factor
    if any(conjugated[v]!=-trace.get(v,0) for v in set(conjugated)|set(trace)):
        raise ArithmeticError("The trace has incorrect charge conjugation")
    raw = {chain[8].index[v]:c for v,c in literal.items() if c}
    if (not raw or len(raw)!=r["unreduced_differential_terms"] or combine(chain[8].projection,raw)):
        raise ArithmeticError("The literal derivative fails the finite trace identities")
    letters = [(a,b,()) for a in range(6) for b in range(6) if a or b]
    diagonal = CoordinateCheck(None,3,w,letters)
    key = diagonal.monomial(r["cartan_monomial"],(1+sum(w)).bit_length(),7)
    coefficient = diagonal.polynomial(trace.items()).get(key,0)
    if not coefficient or str(coefficient)!=r["cartan_coefficient"]:
        raise ArithmeticError("The ordinary diagonal polynomial disagrees")

    prime = 1000033
    ranks = []
    previous = None
    for y,minor in zip((6,7),r["stable_minors"],strict=True):
        source, target = chain[y], chain[y+1]
        height,width = (dy[k,-1][0] for k in (y+1,y))
        matrix = nmod_mat(height,width,prime)
        entries = []
        for j,terms in enumerate(source.parities[-1].orbits):
            split = Counter()
            for i,c in terms.items():
                split.update({target.index[v]:c*k for v,k in classical(source.words[i]).items()})
            image = target.parities[-1].eigen_coordinates({i:c for i,c in split.items() if c})
            entries.append(image)
            for i,c in image.items():
                matrix[i,j] = int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
        rank = matrix.rank()
        if rank!=check_minor(minor,height,width,entries):
            raise ArithmeticError("The second-prime full rank differs from the first-prime minor")
        if previous is not None and any(combine(entries,v) for v in previous):
            raise ArithmeticError("The two rational stable maps do not compose to zero")
        previous = entries
        ranks.append(rank)
    if (ranks!=r["stable_ranks"] or sum(ranks)!=dy[7,-1][0] or
            [dy[k,-1][0] for k in (6,7,8)]!=r["stable_dimensions"] or
            [dy[k,-1][1] for k in (6,7,8)]!=r["finite_dimensions"]):
        raise ArithmeticError("The stable complex does not certify vanishing")
    shapes,values=coefficients(10,repository)
    possible=set(shapes)
    for a in range(6,11):
        possible.difference_update(s for s,m in zip(shapes,values[a,10-a,0,0,0],strict=True) if m)
    witness = {s:m for s,m in zip(shapes,values[w],strict=True) if s in possible and m}
    if witness!={(5,5):1} or r["diagram"]!=[5,5]:
        raise ArithmeticError("The signed cycle character does not isolate the rectangle")
    rectangle=tuple(r["diagram"])
    corners={rectangle[:i]+(v-1,)+rectangle[i+1:] for i,v in enumerate(rectangle)
             if i+1==len(rectangle) or v>rectangle[i+1]}
    predecessor=tuple(r["translation_parent_diagram"])
    if (corners!={predecessor} or r["translation_parent_negative"]!=0
            or not any(row[:3]==[5,4,0] for row in r["proper_parent_parities"])):
        raise ArithmeticError("The translation predecessor has not been excluded")
    totals,charges=Counter(),Counter()
    for weight,values_at_weight in values.items():
        m=values_at_weight[shapes.index((5,5))]
        if m:
            j=20+sum(weight[:2])
            totals[j]+=m
            charges[j]+=1
    if (dict(totals)!={int(j):m for j,m in r["diagram_dimensions_by_level"].items()}
            or dict(charges)!={int(j):m for j,m in r["diagram_charges_by_level"].items()}):
        raise ArithmeticError("The level distribution differs from the signed characters")
    return dict(certificate_sha256=digest(path),finite_colour_method="antisymmetrizer",trace_terms=len(trace),
                cancelled_derivative_terms=len(raw),cartan_coefficient=str(coefficient),stable_check_prime=prime,
                stable_ranks=ranks,stable_cohomology=dy[7,-1][0]-sum(ranks),
                total_ordinary_charges=sum(charges.values()),total_diagram_dimension=sum(totals.values()))


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--certificate",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=review(a.repository.resolve(),a.data,a.certificate)
    raw=(json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The independent pure dotted review differs")
    print(result)
