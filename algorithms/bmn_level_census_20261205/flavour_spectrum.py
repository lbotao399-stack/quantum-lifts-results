"""Recover the complete ordinary flavour character at every fully certified spin."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
from zipfile import ZipFile

from level_coverage import coverage
from review_three import weight_multiplicity


def flavour_weights(highest):
    first, second, third = highest
    weights = Counter()
    for left in range(second, first+1):
        for right in range(third, second+1):
            for entry in range(right, left+1):
                weights[entry, left+right-entry, sum(highest)-left-right] += 1
    dimension = (first-second+1)*(second-third+1)*(first-third+2)//2
    if sum(weights.values()) != dimension:
        raise ArithmeticError("The interlacing patterns do not reproduce the Weyl dimension")
    return weights


def ordinary_checks(folder, group):
    rows = {}
    with ZipFile(folder/(group+".zip")) as archive:
        two = json.loads(archive.read("review.json"))["highest_weight_results"]
    for block in sorted(two, key=lambda row: row["weight"][1]):
        first, second, third = weight = tuple(block["weight"])
        if third != 0:
            raise ValueError("The two-flavour archive has a third flavour")
        ordinary = Counter(dict(enumerate(block["cohomology"])))
        if second:
            ordinary.update(rows[first+1,second-1,0])
        rows[weight] = ordinary
    with ZipFile(folder/("three-"+group+".zip")) as archive:
        for block in json.loads(archive.read("review.json")):
            weight = tuple(block["weight"])
            if (weight in rows or not block["complete"] or block["group"] != group or
                    block["proper_lower"] != block["cohomology_upper"]):
                raise ValueError("Incomplete direct ordinary-weight certificate")
            rows[weight] = Counter(dict(enumerate(block["cohomology_upper"])))
    for path in sorted(folder.glob("column-"+group+"-*.zip")):
        with ZipFile(path) as archive:
            block = json.loads(archive.read("column.json"))
        weight = tuple(block["weight"])
        if (weight in rows or not block["complete"] or block["group"] != group or
                block["proper_lower"] != block["cohomology_upper"]):
            raise ValueError("Incomplete compact ordinary-weight certificate")
        rows[weight] = Counter(dict(enumerate(block["cohomology_upper"])))
    return rows


def calculate(repository, folder, group):
    ledger = coverage(repository, folder, group)
    degree = ledger["level"]//2
    ordinary = [(i,j,degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
    highest = sorted({tuple(sorted(w,reverse=True)) for w in ordinary}, reverse=True)
    coefficients = {w:flavour_weights(w) for w in highest}
    for w, counts in coefficients.items():
        if any(counts[v] != weight_multiplicity(w,v) for v in ordinary):
            raise ArithmeticError(("The Weyl alternating sum differs from the interlacing count",w))
    by_weight = {w:{} for w in highest}
    for block in ledger["blocks"]:
        weight, spin = tuple(block["weight"]), block["spin"]
        if spin in by_weight[weight]:
            raise ValueError("Duplicate highest weight and spin")
        by_weight[weight][spin] = block
    spins = sorted(by_weight[highest[0]])
    if any(sorted(row) != spins for row in by_weight.values()):
        raise ValueError("Incomplete set of highest-weight/spin positions")
    complete_indices = {}
    for weight, row in by_weight.items():
        if all(b["cohomology"] is not None for b in row.values()):
            if sum((-1)**s*(b["cochains"]-b["cohomology"]) for s,b in row.items()):
                raise ArithmeticError(("The unsigned cohomology fails its Euler characteristic",weight))
            # The archived index uses letter-length parity. A spin-s word has degree-s letters.
            complete_indices[weight] = sum((-1)**(degree-s)*b["cohomology"] for s,b in row.items())
    archived = {}
    with (repository/"data/N4_Sp3_G2_BMN_j30_direct_index_20261117.csv").open() as f:
        for record in csv.DictReader(f):
            if record["group"] != group or int(record["level"]) != ledger["level"]:
                continue
            weight = tuple(map(int, record["highest_weight"].split(",")))
            if weight not in by_weight or weight in archived:
                raise ValueError("Unknown or repeated weight in the independent parity index")
            archived[weight] = int(record["exact_parity_index"])
    compared = sorted(archived.keys() & complete_indices.keys())
    if not archived or any(complete_indices[w] != archived[w] for w in compared):
        raise ArithmeticError("The cohomology disagrees with the independent even-minus-odd length index")
    checks = ordinary_checks(folder,group)
    results = []
    for spin in spins:
        row = [by_weight[w][spin] for w in highest]
        if any(b["cohomology"] is None for b in row):
            continue
        if any(b["proper_product_quotient"] != 0 or b["fortuitous_quotient"] != 0 for b in row):
            raise ValueError("This spectrum requires a complete ordinary proper-product proof")
        nonzero = [(w,b["cohomology"]) for w,b in zip(highest,row,strict=True) if b["cohomology"]]
        multiplicities = [sum(n*coefficients[w][v] for w,n in nonzero) for v in ordinary]
        for v, n in zip(ordinary,multiplicities,strict=True):
            if v in checks and checks[v][spin] != n:
                raise ArithmeticError(("The direct ordinary-weight cohomology differs",v,spin))
        results.append(dict(spin=spin, dimension=sum(multiplicities), highest=nonzero,
                            ordinary=multiplicities, fortuitous_quotient=0, proper_product_quotient=0))
    return dict(group=group,level=ledger["level"],complete=not ledger["open"],nonempty=ledger["nonempty"],
                solved=ledger["solved"],open=ledger["open"],highest_weight_count=len(highest),
                ordinary_weights=ordinary,independently_compared_ordinary_columns=sorted(checks),
                compared_length_parity_indices=[(w, archived[w]) for w in compared],
                complete_rows=results)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",required=True,type=Path)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result = calculate(a.repository.resolve(),a.data.resolve(),a.group)
    encoded = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.verify:
        if encoded != a.verify.read_bytes():
            raise ArithmeticError("The reconstructed flavour spectrum differs")
    else:
        a.out.write_bytes(encoded)
    print(a.group,result["solved"],[(r["spin"],r["dimension"]) for r in result["complete_rows"]])
