"""Solve the exact three projected classical equations controlling the fortieth SU(3) stage."""
import argparse
from math import lcm
from pathlib import Path
import sys

from flint import fmpz_mat
import numpy as np

from action import PRIME
from eliminate import chunks,inventory,pack_relations,select_batches
from shared_targets import read,write


def solve(repository,actions):
    package = repository/"algorithms/su3_independent_prime_20261118"
    plan = read(package/"runtime/work/sp3-native.nosync/su3_second_correction_profiles_v1.json")
    ref = {r["target"]:r for r in read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")["targets"]
           if r["equation"] == 2}
    groups = (14,38)
    possible = sorted(set.union(*(set(plan["sources"][s]["targets"]) for s in groups)))
    ordered = [t["index"] for t in sorted(plan["targets"],key=lambda t:(t["dimension"],t["index"]))]
    targets = sorted(set(ordered[:27]) & set(possible))
    if targets != [2,16,31] or ordered[27] != 24:
        raise ValueError("The original incidence or production ordering differs")
    entries = {}
    widths = [ref[t]["coordinates"] for t in targets]
    bounds = np.cumsum([0]+widths).tolist()
    for j,t in enumerate(targets):
        subset = dict(ref[t],matrices=[b for b in ref[t]["matrices"] if b[0]=="second_Q0" and b[1] in groups])
        for block in inventory(package,actions,subset,2,t,True):
            for start,rows,_ in chunks(block):
                for i,row in enumerate(rows,start):
                    entries.setdefault(i,{})[j] = row

    def batches():
        indices = sorted(entries)
        for start in range(0,len(indices),32):
            chosen = indices[start:start+32]
            rational = []
            residue = np.zeros((len(chosen),bounds[-1]),dtype=np.uint32)
            for k,i in enumerate(chosen):
                parts = entries[i]
                den = lcm(*(d for d,_ in parts.values()))
                full = [0]*bounds[-1]
                inv = pow(den,-1,PRIME)
                for j,(d,row) in parts.items():
                    full[bounds[j]:bounds[j+1]] = [(den//d)*v for v in row]
                residue[k] = [(n%PRIME)*inv%PRIME for n in full]
                rational.append((den,full))
            yield chosen,rational,residue

    if len(entries)!=sum(plan["sources"][s]["dimension"] for s in groups):
        raise ArithmeticError("An original source coefficient is missing")
    pivots,cols,rows,denoms,minor = select_batches(batches(),min(len(entries),bounds[-1]))
    print("selected",len(pivots),minor,flush=True)
    rhs = read(Path(__file__).with_name("data")/"native-rhs/2-31.json.gz")
    numerator = [0]*bounds[-1]
    numerator[bounds[-2]:] = rhs["numerators"]
    square = fmpz_mat([[row[j] for j in cols] for row in rows]).transpose()
    den,c = pack_relations([(rhs["denominator"],numerator)],square,fmpz_mat(rows),denoms,cols)[0]
    return {"classical_source_profiles":groups,"possible_target_profiles":possible,"prefix_targets":targets,
            "production_second_targets_before_threshold":ordered[:27],"next_second_target":ordered[27],
            "variables":len(entries),"evaluations":bounds[-1],"source_minor_order":len(pivots),
            "source_minor_mod_1000033":minor,"minor_evaluations":cols,"minor_variables":pivots,
            "denominator":den,"nonzero_native_coefficients":[[i,v] for i,v in zip(pivots,c,strict=True) if v]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("repository","actions","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    a = parser.parse_args()
    answer = solve(a.repository,a.actions)
    write(a.out,answer)
    print("solved",len(answer["nonzero_native_coefficients"]),answer["evaluations"])
