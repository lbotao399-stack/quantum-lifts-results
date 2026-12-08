"""Compute the common classical cokernel and its action on the first correction."""
import argparse
from fractions import Fraction
from hashlib import sha256
from math import gcd, lcm
from pathlib import Path

from flint import fmpz_mat
import numpy as np

from action import PRIME
from eliminate import chunks, inventory
from quantum_components import independent_minor
from shared_targets import interface_batches, read, units, write


def mixed_conditions(charts, folder):
    report = read(folder/"result.json")
    packet_path = folder/"chart.json.gz"
    if not report.get("classical_only") or sha256(packet_path.read_bytes()).hexdigest() != report["chart_sha256"]:
        raise ValueError("Supply the authenticated joint classical chart")
    packet = read(packet_path)
    for (path, _), component in zip(charts, packet["local"], strict=True):
        if sha256((path/"result.json").read_bytes()).hexdigest() != component["result_sha256"]:
            raise ValueError("The local classical charts must match the joined calculation")
    local = packet["local"]
    width = report["remaining_scalar_equations"]
    pivots = packet["interface_pivots"]
    kept = packet["interface_minor_columns"]
    omitted = sorted(set(range(width)) - set(kept))
    selected = {}
    for ids, rows, _ in interface_batches(charts, local, width):
        selected.update((i, row) for i, (_,row) in zip(ids, rows, strict=True) if i in pivots)
    rows = [selected[i] for i in pivots]
    square = fmpz_mat([[row[j] for j in kept] for row in rows])
    extra = fmpz_mat([[row[j] for j in omitted] for row in rows])
    coeffs, den = square.solve(extra).numer_denom()
    nulls = []
    for h, col in enumerate(omitted):
        values = [0] * width
        values[col] = int(den)
        for i,j in enumerate(kept):
            values[j] = -int(coeffs[i,h])
        factor = gcd(*values)
        nulls.append([v//factor for v in values])
    return local, nulls


def calculate(repository, actions, classical, coupled, joint, out):
    ccharts = [(p,read(p/"result.json")) for p in classical]
    local, mixed = mixed_conditions(ccharts,joint)
    full = [read(p/"result.json") for p in coupled]
    widths = [s["rational_rank"]-c["rational_rank"] for (_,c),s in zip(ccharts,full,strict=True)]
    dim = sum(widths) + len(mixed)
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    controls = {t["target"]:t for t in ref["targets"] if t["equation"] == 2}
    components = {}
    total = {}
    directions = []
    start = 0
    raw_checks = 0
    for (_,classical_chart), folder, chart, width, shared in zip(ccharts,coupled,full,widths,local,strict=True):
        target = chart["target"]
        pivots = chart["pivot_variables"]
        rank = classical_chart["rational_rank"]
        if (target != classical_chart["target"] or chart["order"] != 2 or chart["classical_only"]
                or chart["target_dimension"] != len(pivots) or pivots[:rank] != classical_chart["pivot_variables"]
                or any(i >= 28311 for i in pivots[rank:])):
            raise ValueError("The full local chart must begin with the same classical basis")
        weights = [[0]*dim for _ in pivots]
        for j in range(width):
            weights[rank+j][start+j] = 1
        start += width
        for h, condition in enumerate(mixed, sum(widths)):
            for k,j in enumerate(shared["shared_pivot_positions"], shared["offset"]):
                weights[j][h] = condition[k]
        live = [j for j,row in enumerate(weights) if any(row)]
        active_cols = [h for h in range(dim) if any(weights[j][h] for j in live)]
        # Solve for the actual rational functionals on uneliminated target
        # evaluations. A local pivot row with denominator d has integer
        # evaluation vector d times its native vector.
        blocks = inventory(repository/"algorithms/su3_independent_prime_20261118",
                           actions,controls[target],2,target,False)
        native = {}
        for block in blocks:
            for i, rows, _ in chunks(block):
                native.update(enumerate(rows,i))
        coords = chart["pivot_evaluations"]
        base = fmpz_mat([[native[i][1][j] for j in coords] for i in pivots])
        rhs = fmpz_mat([[native[i][0]*weights[k][h] for h in active_cols] for k,i in enumerate(pivots)])
        dual, denominator = base.solve(rhs).numer_denom()
        denominator = int(denominator)
        encoded = sha256()
        for i in range(dual.nrows()):
            for j in range(dual.ncols()):
                encoded.update((hex(int(dual[i,j]))+"\n").encode("ascii"))
        directions.append({"target":target,"evaluations":coords,"conditions":active_cols,
                           "pivot_variables":pivots,"pivot_pairings":[[j,weights[j]] for j in live],
                           "denominator_hex":hex(denominator),"numerators_hex_lines_sha256":encoded.hexdigest()})
        coefficients = {i:(d,[sum(row[j]*weights[j][h] for j in live) for h in active_cols])
                        for i,d,row in units(folder,chart)}
        if native.keys() != coefficients.keys():
            raise ArithmeticError("The local action and chart cover different sources")
        for kind,s,offset,n,_,_,_ in blocks:
            source = {}
            for first in range(offset,offset+n,32):
                ids = range(first,min(offset+n,first+32))
                vals = fmpz_mat([[native[i][1][j] for j in coords] for i in ids])*dual
                for k,i in enumerate(ids):
                    d,row = coefficients[i]
                    if any(int(vals[k,j])*d != denominator*native[i][0]*x for j,x in enumerate(row)):
                        raise ArithmeticError("The local chart fails the original rational functional")
                    scaled = [Fraction(0)]*dim
                    for h,x in zip(active_cols,row,strict=True):
                        scaled[h] = Fraction(x,d)
                    accumulated = total.setdefault(i,[Fraction(0)]*dim)
                    for h in active_cols:
                        accumulated[h] += scaled[h]
                    if kind == "second_Q1":
                        source[i] = scaled
                raw_checks += len(ids)*len(active_cols)
            if source:
                components[target,s] = source
    if any(any(row) for i,row in total.items() if i >= 28311):
        raise ArithmeticError("A common classical boundary has a nonzero pairing")
    first = {i:row for i,row in total.items() if i < 28311}
    ids = np.asarray(sorted(first),dtype=np.int64)
    def residues(rows,indices):
        return np.asarray([[int(v.numerator)*pow(int(v.denominator),-1,PRIME)%PRIME for v in rows[i]]
                           for i in indices],dtype=np.int32).T.copy()
    lower = independent_minor(residues(first,ids),ids)
    if lower["rank"] != dim:
        raise ArithmeticError("The quantum image does not fill this joint cokernel")
    # Numerator rows encode each functional in the original variable
    # normalization. The denominator belongs to the entire row.
    def serialize(rows):
        encoded = []
        for i,row in sorted(rows.items()):
            den = lcm(*(v.denominator for v in row))
            encoded.append([int(i),den,[int(v*den) for v in row]])
        return encoded
    out.mkdir(parents=True,exist_ok=True)
    values = {"evaluations":directions,"first_coefficients":serialize(first),
              "components":[{"target":t,"source":s,"rows":serialize(rows)} for (t,s),rows in components.items()]}
    path = out/"joint-quotient.json.gz"
    write(path,values)
    result = {"targets":[v["target"] for v in full],"local_cokernels":widths,"shared_conditions":mixed,
              "first_directions":len(first),"second_directions":len(total)-len(first),
              "full_quotient_dimension":dim,"rational_functional_pairings":raw_checks,
              "zero_classical_pairings":(len(total)-len(first))*dim,"quantum_minor_mod_1000033":lower,
              "data_sha256":sha256(path.read_bytes()).hexdigest()}
    write(out/"joint-quotient.json",result)
    return result


if __name__ == "__main__":
    import json
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","actions","joint","out"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("classical","coupled"):
        p.add_argument("--"+name,type=Path,nargs="+",required=True)
    a = p.parse_args()
    print(json.dumps(calculate(a.repository,a.actions,a.classical,a.coupled,a.joint,a.out),indent=2))
