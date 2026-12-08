"""Transport level-23 Cartan image bounds across the registered degree-eleven weights."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from flint import fmpq_mat

from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from review_schur_census import coefficients
from schur_characters import branching


def calculate(repository, data):
    extended = data / "su3-degree11-extended-census.json"
    base = data / "su3-degree11-census.json"
    dressings = data / "su3-level23-dressings.json"
    span = data / "su3-level23-span.zip"
    review = data / "su3-level23-span-review.json"
    ten = data / "su3-degree10-census.json"
    current, original, measured, checked, prior = map(read, (extended, base, dressings, review, ten))
    for path in (base, span, review):
        if measured["input_sha256"][path.name] != digest(path):
            raise ValueError("Level-23 ranks use different inputs")
    for name, pin in current["input_sha256"].items():
        if digest(data / name) != pin:
            raise ValueError("Degree-eleven input differs: " + name)
    if (current["cutoff"] != CUTOFFS[3] or current["degree"] != 11 or current["colours"] != 3
            or original["cartan_theorem_sha256"] != current["cartan_theorem_sha256"]
            or checked["archive_sha256"] != digest(span)
            or len(prior["degree_ten"]["detected"]) != prior["degree_ten"]["diagram_count"]
            or measured["full_window_lower"] != original["full_window_permanent_lower"] + measured["increase"]):
        raise ValueError("Inconsistent source window, Cartan target or prior lower bound")

    known = {tuple(r["diagram"]): (r["negative"], r["positive"]) for r in current["detected"]}
    for item in original["detected"]:
        if known[tuple(item["diagram"])] != (item["negative"], item["positive"]):
            raise ValueError("A previously certified diagram or multiplicity changed")
    shapes, character = coefficients(11, repository)
    weights = {r[2:7] for r in blocks(3, CUTOFFS[3]) if r[-2:] == (0, 1) and sum(r[2:7]) == 11}
    for w in weights:
        strips = branching(w)
        if character[w] != [strips.get(s, 0) for s in shapes]:
            raise ArithmeticError("Signed permutations and strip addition give different characters")

    witnesses = []
    with ZipFile(span) as z:
        manifest = json.loads(z.read("level.json"))
        for entry in manifest["representatives"]:
            packet = json.loads(z.read(entry["member"]))
            w = tuple(packet["weight"])
            if w not in weights:
                continue
            mult = branching(w)
            unseen = {s:m for s,m in mult.items() if s not in known}
            observed = Counter()
            for sector in packet["nonzero_sectors"]:
                observed[sector["parity"]] += sector["dimension"]
            residual = [observed[p] - sum(m*known[s][i] for s,m in mult.items() if s in known)
                        for i,p in enumerate((-1, 1))]
            if not unseen and any(residual):
                raise ArithmeticError("A completely known charge disagrees with its independent basis")
            if unseen:
                witnesses.append((w, unseen, residual, len(entry["orbit"])))
    witnesses.sort(key=lambda row: (len(row[1]), row[0]))
    missing = sorted({s for _,u,_,_ in witnesses for s in u})
    if not missing or len(missing) != len(witnesses):
        raise ValueError("Expected a square system on the unresolved level-23 diagrams")
    rows = [[u.get(s, 0) for s in missing] for _,u,_,_ in witnesses]
    matrix = fmpq_mat(rows)
    if abs(matrix.det()) != 1:
        raise ArithmeticError("The unresolved character system is not unimodular")

    levels = []
    totals = Counter()
    for level in range(22, CUTOFFS[3]+1):
        ordinary = [w for w in weights if 22 + sum(w[:2]) == level]
        objective = [sum(character[w][shapes.index(s)] for w in ordinary) for s in missing]
        dual = matrix.transpose().solve(fmpq_mat([[v] for v in objective]))
        if any(v.q != 1 or v < 0 for row in dual.tolist() for v in row):
            raise ArithmeticError("The required charge functional is not a nonnegative integral combination")
        factors = [int(dual[i,0]) for i in range(len(witnesses))]
        # Check the identity independently on every missing shape by strip addition.
        for s,c in zip(missing, objective, strict=True):
            if sum(k*branching(w).get(s, 0) for k,(w,_,_,_) in zip(factors,witnesses,strict=True)) != c:
                raise ArithmeticError("The proposed positive combination misses a diagram")
        gain = [sum(k*r[i] for k,(_,_,r,_) in zip(factors,witnesses,strict=True)) for i in (0, 1)]
        certified = [sum(sum(m*known[s][i] for s,m in branching(w).items() if s in known)
                         for w in ordinary) for i in (0, 1)]
        old = current["by_level"][str(level)]
        if certified != [old["negative"], old["positive"]]:
            raise ArithmeticError("Known diagrams were counted twice or omitted")
        levels.append(dict(level=level, ordinary_charges=len(ordinary), character=objective,
                           witness_coefficients=factors, additional_by_parity=gain))
        totals.update(negative=gain[0], positive=gain[1], detected=sum(certified))
    if (totals["detected"] != current["degree_eleven_permanent_lower"]
            or sum(levels[1]["additional_by_parity"]) != measured["increase"]
            or levels[1]["witness_coefficients"] != [orbit for _,_,_,orbit in witnesses]
            or current["full_window_permanent_lower"] - totals["detected"]
                != original["full_window_permanent_lower"] - original["degree_eleven_permanent_lower"]):
        raise ArithmeticError("The level-23 or full-window contributions do not reconcile")
    increase = totals["negative"] + totals["positive"]
    return dict(colours=3, cutoff=CUTOFFS[3], degree=11, detected_diagrams=len(known),
                missing_at_level23=missing, witnesses=[dict(weight=w, remaining_character=row,
                    remaining_by_parity=r) for (w,_,r,_),row in zip(witnesses,rows,strict=True)],
                physical_levels=levels, additional_by_parity=[totals["negative"],totals["positive"]],
                additional=increase, degree_eleven_permanent_lower=totals["detected"]+increase,
                full_window_permanent_lower=current["full_window_permanent_lower"]+increase,
                previous_published_lower=measured["full_window_lower"],
                input_sha256={p.name:digest(p) for p in (extended,base,dressings,span,review,ten)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data)
    payload = (json.dumps(result, indent=2) + "\n").encode()
    if args.out:
        args.out.write_bytes(payload)
    elif args.verify.read_bytes() != payload:
        raise ArithmeticError("The transported degree-eleven image certificate differs")
    print(result["additional"], result["degree_eleven_permanent_lower"], result["full_window_permanent_lower"])
