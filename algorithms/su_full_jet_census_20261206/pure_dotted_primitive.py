"""Construct the length-seven SU(3) trace at dotted degree (5,5) and test stable lifting."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat

from cartan_dressings import Diagonal
from cartan_target_ranks import finite_columns, residue
from degree_ten_census import digest, read
from filtered import kernel
from graded_column import TraceSpace, combine
from low_levels import native
from orbit_level import dimensions
from review_cartan_target_ranks import check_minor
from review_schur_census import coefficients
from schur_census import characters
from schur_characters import branching
from schur_survivors import parity_index
from sparse_minor import minor


WEIGHT = (5,5,0,0,0)


def stable_columns(su, before, after):
    source, target = before.parities[-1], after.parities[-1]
    for terms in source.orbits:
        trace = {before.words[i]:c for i,c in terms.items()}
        image = {after.index[w]:c for w,c in su.differential(trace).items()}
        yield {i:residue(c) for i,c in target.eigen_coordinates(image).items()}


def solve(repository, data):
    su = native(repository)
    counts = data/"su3-cochains.csv.gz"
    archive = data/"su3-cartan-targets.zip"
    ten = data/"su3-degree10-census.json"
    certified = read(ten)["degree_ten"]
    if len(certified["detected"]) != certified["diagram_count"]:
        raise ValueError("The degree-ten Cartan proof is incomplete")
    with ZipFile(archive) as packet:
        original = json.loads(packet.read("5-5-0-0-0/certificate.json"))
        review = json.loads(packet.read("5-5-0-0-0/review.json"))
    if (original["cochain_sha256"] != digest(counts) or review["kernel_upper"] != 0
            or [7,-1,1] not in review["sectors"]):
        raise ValueError("The finite length-seven channel has changed")
    dy = dimensions(data,3,30)[WEIGHT]
    column = {y:TraceSpace(su,3,WEIGHT,y,[dy[y,p] for p in (-1,1)],"coefficients")
              for y in (6,7,8)}
    determinants = []
    for y in (6,7):
        vectors = list(stable_columns(su,column[y],column[y+1]))
        height = dy[y+1,-1][0]
        witness = minor(height,vectors)
        if check_minor(witness,height,dy[y,-1][0],vectors) != len(witness["rows"]):
            raise ArithmeticError("Stable trace minor failed")
        determinants.append(witness)
    stable_ranks = [len(m["rows"]) for m in determinants]
    if sum(stable_ranks) != dy[7,-1][0]:
        raise ArithmeticError(("The stable negative-parity space is not exhausted",dy[7,-1],stable_ranks))

    row = next(r for r in original["sectors"] if (r["length"],r["parity"])==(7,-1))
    section = row["joint"]["columns"]
    action = list(finite_columns(su,column[7],column[8],-1))
    system = fmpq_mat(dy[8,-1][1],len(section))
    for k,j in enumerate(section):
        for i,c in action[j].items():
            system[i,k] = c
    null = kernel(system)
    if null.ncols()!=1:
        raise ArithmeticError("The selected native trace section does not have a unique cycle")
    frame = column[7].parities[-1]
    trace = Counter()
    for k,j in enumerate(section):
        for i,c in frame.orbits[frame.selected[j]].items():
            trace[column[7].words[i]] += c*null[k,0]
    trace = {w:c for w,c in trace.items() if c}
    full = su.differential(trace)
    if combine(column[8].projection,{column[8].index[w]:c for w,c in full.items()}):
        raise ArithmeticError("The trace is not closed at three colours")
    diagonal = Diagonal(3,WEIGHT)
    monomial, = row["cartan_monomials"]
    coefficient = diagonal.expression(trace).get(tuple(monomial),0)
    if not coefficient:
        raise ArithmeticError("The chosen diagonal functional kills the proposed cycle")

    ordinary = characters(counts,10)
    parents = []
    for a in range(6):
        for b in range(6):
            if (a,b) in ((0,0),(5,5)):
                continue
            negative,positive = parity_index(ordinary[a,b,0,0,0],a+b)
            if negative or positive<0:
                raise ArithmeticError("A negative-parity proper factor or translation parent exists")
            parents.append([a,b,negative,positive])
    shapes, table = coefficients(10,repository)
    index = shapes.index((5,5))
    pure = [parity_index(ordinary[a,10-a,0,0,0],10)[0] for a in range(5,11)]
    if pure != [1,0,0,0,0,0]:
        raise ArithmeticError("The negative-parity pure dotted character does not isolate (5,5)")
    predecessor = (5,4,0,0,0)
    if branching(predecessor).get((5,4))!=1 or parity_index(ordinary[predecessor],9)[0]:
        raise ArithmeticError("A negative-parity translation parent can reach the rectangle")
    distribution = Counter()
    counts_by_level = Counter()
    for w,entries in table.items():
        m = branching(w).get((5,5),0)
        if m!=entries[index]:
            raise ArithmeticError("Signed permutation cycles and strip tableaux differ")
        if m:
            level = 20+sum(w[:2])
            distribution[level] += m
            counts_by_level[level] += 1
    return dict(colours=3,weight=WEIGHT,degree=10,length=7,parity=-1,
                input_sha256={p.name:digest(p) for p in (counts,archive,ten)},
                finite_dimensions=[dy[y,-1][1] for y in (6,7,8)],
                finite_ranks=[row["incoming"],len(row["differential"]["rows"])],
                stable_dimensions=[dy[y,-1][0] for y in (6,7,8)],stable_ranks=stable_ranks,
                stable_minors=determinants,prime=original["prime"],
                trace=[[w,str(c)] for w,c in sorted(trace.items())],
                unreduced_differential_terms=len(full),cartan_monomial=monomial,cartan_coefficient=str(coefficient),
                proper_parent_parities=parents,diagram=[5,5],pure_negative=pure,
                translation_parent_diagram=[5,4],translation_parent_negative=0,
                diagram_dimensions_by_level=dict(sorted(distribution.items())),
                diagram_charges_by_level=dict(sorted(counts_by_level.items())))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=solve(a.repository.resolve(),a.data)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The pure dotted primitive certificate differs")
    print(result["finite_ranks"],result["stable_ranks"],len(result["trace"]),result["cartan_coefficient"],
          result["diagram_dimensions_by_level"])
