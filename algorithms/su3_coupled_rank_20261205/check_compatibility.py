"""Verify the annihilator of the shared image on every original source coordinate."""
import argparse
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_mat, nmod_mat

from action import PRIME
from eliminate import chunks, inventory
from shared_targets import read, units


def verify(package, reference, actions, folders, native_review, payload):
    data = read(payload)
    charts = [read(f / "result.json") for f in folders]
    keys = [(c["order"], c["target"]) for c in charts]
    if (keys != [tuple(k) for k in data["targets"]] or len(set(keys)) != len(keys)
            or [sha256((f/"result.json").read_bytes()).hexdigest() for f in folders] != data["local_result_sha256"]):
        raise ValueError("The list of local coordinates changed")
    relation = data["relations"]
    count = len(relation)
    distinguished = {tuple(v["distinguished"]) for v in relation}
    dimensions = dict(zip(keys, (c["rational_rank"] for c in charts), strict=True))
    review = read(native_review)
    if (sum(dimensions.values()) - count != review["rational_rank"] or not review["native_minor_mod_1000033"]
            or [(v["order"],v["target"]) for v in review["targets"]] != keys or len(distinguished) != count):
        raise ArithmeticError("The codimension and the independently verified original minor disagree")
    weights = {}
    for h, item in enumerate(relation):
        terms = {(o,t,j):v for o,t,j,v in item["terms"]}
        key = tuple(item["distinguished"])
        if (len(terms) != len(item["terms"]) or terms.keys() & distinguished != {key}
                or terms[key] <= 0 or gcd(*terms.values()) != 1):
            raise ArithmeticError("The compatibility rows are not primitive and independent")
        for (o,t,j), v in terms.items():
            rank = dimensions[o,t]
            if not 0 <= j < rank or not v:
                raise ValueError("Invalid local target coordinate")
            if (o,t) not in weights:
                weights[o,t] = fmpz_mat(rank, count)
            weights[o,t][j,h] = v

    accumulated = {}
    seen = set()
    summaries = []
    native_targets = {(t["equation"], t["target"]):t for t in read(reference)["targets"]}
    for key, chart, folder in zip(keys, charts, folders, strict=True):
        if key not in weights:
            continue
        # Pair the candidate covectors directly with all original numeric rows,
        # using the local pivot minor only to express the linear functionals.
        blocks = inventory(package, actions, native_targets[key], *key, False)
        pivots = chart["pivot_variables"]
        columns = chart["pivot_evaluations"]
        original = {}
        for block in blocks:
            for start, rows, residues in chunks(block):
                for pos, row in enumerate(residues[:,columns].tolist(), start):
                    if pos in original:
                        raise ValueError("Repeated native source coordinate")
                    original[pos] = row
        square = nmod_mat([original[i] for i in pivots], PRIME)
        if int(square.det()) != chart["minor_mod_1000033"]:
            raise ArithmeticError("The original coordinate minor has changed")
        tests = square.solve(nmod_mat([[int(x) % PRIME for x in row] for row in weights[key].tolist()], PRIME))
        exact = set()
        entries = list(units(folder, chart))
        for start in range(0, len(entries), 32):
            batch = entries[start:start+32]
            reduced = nmod_mat([original[i] for i,_,_ in batch], PRIME) * tests
            values = fmpz_mat([row for _,_,row in batch]) * weights[key]
            for k,(i,d,_) in enumerate(batch):
                row = [int(values[k,h]) for h in range(count)]
                if any(value % PRIME != (int(reduced[k,h]) * d) % PRIME for h,value in enumerate(row)):
                    raise ArithmeticError("An original modular action disagrees with its rational pairing")
                if i in exact:
                    raise ArithmeticError("Repeated local relation")
                exact.add(i)
                seen.add(i)
                if any(row):
                    old_d, old = accumulated.get(i, (1, [0] * count))
                    common = lcm(old_d,d)
                    added = [(common//old_d)*a + (common//d)*b for a,b in zip(old,row,strict=True)]
                    if any(added):
                        accumulated[i] = common, added
                    else:
                        accumulated.pop(i, None)
        if exact != original.keys():
            raise ArithmeticError("Incomplete incidence inventory")
        summaries.append({"order":key[0],"target":key[1],"original_rows":len(original),
                          "matrices":len(blocks),"coordinate_pairings":len(original)*count})
    if accumulated:
        raise ArithmeticError("A proposed compatibility condition is nonzero on the rational image")
    return {"relations":count,"joint_rank":review["rational_rank"],
            "original_minor_mod_1000033":review["native_minor_mod_1000033"],
            "nontrivial_target_tests":summaries,"distinct_support_variables":len(seen),
            "exact_summed_pairings":len(seen)*count,"independent_impossible_unit_sources":len(distinguished)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("package", "reference", "actions", "native-review", "payload"):
        p.add_argument("--"+arg, type=Path, required=True)
    p.add_argument("--charts", type=Path, nargs="+", required=True)
    p.add_argument("--write", type=Path)
    a = p.parse_args()
    raw = json.dumps(verify(a.package,a.reference,a.actions,a.charts,a.native_review,a.payload), indent=2) + "\n"
    if a.write:
        a.write.write_text(raw)
    print(raw, end="")
