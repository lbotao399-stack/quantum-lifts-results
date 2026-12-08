"""Classify the primitive (5,5) seven-letter rectangle at three and all higher colours."""
import argparse
from collections import Counter
import json
from math import factorial, prod
from pathlib import Path

from flint import nmod_mat

from cartan_target_ranks import finite_columns, residue
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from graded_column import TraceSpace, combine
from low_levels import native
from pure_dotted_primitive import WEIGHT
from review import classical
from review_cartan_target_ranks import check_minor
from review_cochain_dimensions import colour, permutations_by_type
from schur_characters import partitions
from sparse_minor import minor


def letter_trace(cycles):
    # All pure dotted Taylor letters are odd. Each cycle takes a nonconstant monomial.
    values = {(0,0):1}
    for k in cycles:
        raised = Counter()
        for (a,b),c in values.items():
            for da in range(0,6-a,k):
                for db in range(0,6-b,k):
                    if da or db:
                        raised[a+da,b+db] += (-1)**(k-1)*c
        values = raised
    return values.get((5,5),0)


def dimensions(repository):
    trace = colour_traces(repository)
    table = {}
    for y in (6,7,8):
        counts = Counter()
        for cycles in partitions(y):
            size = factorial(y)//prod(k**m*factorial(m) for k,m in Counter(cycles).items())
            if size!=permutations_by_type(y)[cycles]:
                raise ArithmeticError("The cycle class sizes differ")
            signed = size*letter_trace(cycles)
            for n in (3,4,5,6,8):
                ordinary,twisted = trace(n,cycles)
                other,transposed = colour(n if n<=6 else 0,cycles)
                if (ordinary,twisted)!=(other,(-1)**y*transposed):
                    raise ArithmeticError("The two traceless colour characters differ")
                for parity in (-1,1):
                    counts[n,parity] += signed*(ordinary+parity*twisted)
        for (n,p),value in counts.items():
            dimension,remainder = divmod(value,2*factorial(y))
            if remainder or dimension<0:
                raise ArithmeticError("Nonintegral cochain multiplicity")
            table[y,n,p] = dimension
    return table


def run(repository, data, certificate=None):
    su = native(repository)
    dy = dimensions(repository)
    primitive_path = data/"su3-pure-dotted-primitive.json"
    original = read(primitive_path)
    if (original["weight"]!=list(WEIGHT) or original["length"]!=7 or original["parity"]!=-1
            or [dy[y,8,-1] for y in (6,7,8)]!=original["stable_dimensions"]
            or [dy[y,3,-1] for y in (6,7,8)]!=original["finite_dimensions"]
            or any(dy[y,6,-1]!=dy[y,8,-1] for y in (6,7,8))):
        raise ArithmeticError("The stable or three-colour boundary data differ")
    result = {}
    for n in (4,5):
        method = "antisymmetrizer" if certificate is not None else "coefficients"
        chain = {y:TraceSpace(su,n,WEIGHT,y,[(dy[y,8,p],dy[y,n,p]) for p in (-1,1)],method)
                 for y in (6,7,8)}
        minors = []
        ranks = []
        for y in (6,7):
            source,target = chain[y],chain[y+1]
            height,width = dy[y+1,n,-1],dy[y,n,-1]
            if certificate is None:
                entries = [{i:residue(c) for i,c in col.items()} for col in finite_columns(su,source,target,-1)]
                found = minor(height,entries)
                ranks.append(len(found["rows"]))
                minors.append(found)
                continue
            witness = certificate["colours"][str(n)]["minors"][y-6]
            entries = []
            second = nmod_mat(height,width,1000033)
            for j,k in enumerate(source.parities[-1].selected):
                raw = Counter()
                for i,c in source.parities[-1].orbits[k].items():
                    raw.update({target.index[v]:c*a for v,a in classical(source.words[i]).items()})
                image = target.parities[-1].project_expression({i:c for i,c in raw.items() if c})
                entries.append(image)
                for i,c in image.items():
                    second[i,j] = int(c.numerator)*pow(int(c.denominator),-1,1000033)%1000033
            rank = check_minor(witness,height,width,entries)
            if second.rank()!=rank:
                raise ArithmeticError("The independent finite rank differs")
            if y==6:
                previous = entries
            elif any(combine(entries,v) for v in previous):
                raise ArithmeticError("The rational pair fails to compose to zero")
            minors.append(witness)
            ranks.append(rank)
        if sum(ranks)!=dy[7,n,-1]:
            raise ArithmeticError(("The two finite images do not exhaust the negative-parity block",n,ranks))
        result[n] = dict(dimensions=[dy[y,n,-1] for y in (6,7,8)],ranks=ranks,minors=minors,cohomology=0)
    stable = dict(from_colours=6,dimensions=original["stable_dimensions"],ranks=original["stable_ranks"],
                  cohomology=0)
    return dict(weight=WEIGHT,length=7,parity=-1,primitive_sha256=digest(primitive_path),
                three_colour_cohomology=1,colours=result,stable=stable,prime=1000003)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    p.add_argument("--receipt",type=Path,help="Save the independent finite-rank replay")
    a=p.parse_args()
    if a.receipt and not a.verify:
        p.error("--receipt requires --verify")
    result=run(a.repository.resolve(),a.data,read(a.verify) if a.verify else None)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The rank classification differs")
    if a.receipt:
        report=dict(certificate_sha256=digest(a.verify),colour_frame="antisymmetrizer",
                    native_check_prime=1000033,rational_compositions_zero=[4,5],
                    ranks={n:r["ranks"] for n,r in result["colours"].items()},stable=result["stable"])
        a.receipt.write_text(json.dumps(report,indent=2)+"\n")
    print({n:r["ranks"] for n,r in result["colours"].items()},result["stable"])
