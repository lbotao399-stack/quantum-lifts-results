"""Compute the complete parent cohomology by adjoining the preceding native degree."""
import argparse
from itertools import accumulate as partial_sums
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

from correction_system import columns, join, packed, pivots, sub, unpacked
from pipeline import encoded, frame
from review_terminal_words import data, verify_action
from sparse_equations import accumulate
from trace_relations import TraceSpace


def initial_ranks(rows, col_offsets, row_offsets):
    basis, records = {}, []
    for begin,end in zip(row_offsets,row_offsets[1:]):
        for raw in rows[begin:end]:
            row = dict(raw)
            while row:
                j = max(row)
                c = row.pop(j)
                if j not in basis:
                    basis[j] = [(k,v/c) for k,v in row.items()]
                    break
                for k,v in basis[j]:
                    accumulate(row,k,-c*v)
        records.append([sum(j>=bound for j in basis) for bound in col_offsets])
    return records


def matrices(record, folder):
    cols = [0,*partial_sums(v["finite"] for v in record["sources"])]
    heights = [0,*partial_sums(v["finite"] for v in record["targets"])]
    rows = [{} for _ in range(heights[-1])]
    for i in range(len(heights)-1):
        for j in range(i+1):
            if not record["sources"][j]["formal"]:
                continue
            a = data(folder/f"Q{i-j}-{j}.json.gz")["finite"]
            for k,l,c in a["entries"]:
                rows[heights[i]+k][cols[j]+l] = fmpq(c)
    return rows,cols,heights


def run(repository, previous, current):
    frame(repository)
    before = json.loads((previous/"result.json").read_bytes())
    after = json.loads((current/"result.json").read_bytes())
    if before["targets"] != after["sources"] or before["group"] != after["group"]:
        raise ValueError("The complete native spaces in the middle differ")
    colours = int(after["group"][3:-1])
    prior,sizes,middle = matrices(before,previous)
    action,other,heights = matrices(after,current)
    if other != middle:
        raise ArithmeticError("Different coordinates in the middle")
    first = [TraceSpace(colours,r["weight"],r["source_length"]) for r in before["interval"]]
    second = [TraceSpace(colours,r["weight"],r["target_length"]) for r in before["interval"]]
    for i,dest in enumerate(second):
        for j,src in enumerate(first[:i+1]):
            if src.all_words:
                verify_action(data(previous/f"Q{i-j}-{j}.json.gz"),src,dest,i-j,colours)
    nonzero_terms = 0
    for row in action:
        total = {}
        for k,c in row.items():
            for j,v in prior[k].items():
                accumulate(total,j,c*v)
                nonzero_terms += 1
        if total:
            raise ArithmeticError("Two consecutive native differentials do not compose to zero")
    incoming = initial_ranks(prior,sizes,middle)
    outgoing = initial_ranks(action,middle,heights)
    pages = []
    for r in range(1,len(outgoing)+1):
        records = []
        for g in range(len(outgoing)):
            h = min(g+r-1,len(outgoing)-1)
            start = max(0,g-r+1)
            cycles = (middle[g+1]-middle[g])-(outgoing[h][g]-outgoing[h][g+1])
            boundaries = incoming[g][start]-(incoming[g-1][start] if g else 0)
            if boundaries>cycles:
                raise ArithmeticError("Too many leading boundaries")
            records.append({"cycles":cycles,"boundaries":boundaries,"classes":cycles-boundaries})
        pages.append(records)
    h = unpacked(after["homogeneous"])
    free = after["free_columns"]
    image = fmpq_mat(len(free),sizes[-1])
    for i,k in enumerate(free):
        for j,c in prior[k].items():
            image[i,j] = c
    for k,row in enumerate(prior):
        values = sub(h,[k],range(len(free))) * image
        if any(values[0,j] != row.get(j,0) for j in range(sizes[-1])):
            raise ArithmeticError("A native boundary fails reconstruction in the full kernel")
    boundary = columns(image,pivots(image))
    identity = fmpq_mat(len(free),len(free))
    for i in range(len(free)):
        identity[i,i] = 1
    independent = pivots(join(boundary,identity))
    reps = [j-boundary.ncols() for j in independent if j>=boundary.ncols()]
    change = join(boundary,columns(identity,reps))
    dual = sub(change.inv(),range(boundary.ncols(),len(free)),range(len(free)))
    if (dual*image).rank() or len(reps) != sum(z["classes"] for z in pages[-1]):
        raise ArithmeticError("Permanent representatives and filtered dimensions disagree")
    return {"group":after["group"],"weights":[r["weight"] for r in after["interval"]],
            "source_dimensions":[a["finite"] for a in before["sources"]],
            "middle_dimensions":[a["finite"] for a in after["sources"]],
            "target_dimensions":[a["finite"] for a in after["targets"]],
            "adjacent_nonzero_products_checked":nonzero_terms,
            "previous_rank":incoming[-1][0],"coupled_rank":outgoing[-1][0],"pages":pages,
            "permanent_representatives":packed(columns(h,reps)),"dual_support":free,
            "permanent_duals":packed(dual)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","previous","current","out"):
        p.add_argument("--"+name,required=True,type=Path)
    a = p.parse_args()
    a.out.write_bytes(encoded(run(a.repository.resolve(),a.previous,a.current)))
