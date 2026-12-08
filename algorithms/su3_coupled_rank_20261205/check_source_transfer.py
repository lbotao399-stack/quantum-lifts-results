"""Verify the complete source transfer on uneliminated cochains and independent rational components."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from action import PRIME
from check_native_stages import source_rows
from check_projection import indices
from shared_targets import read,write


def verify(repository,native,exact,quotient,folder):
    report = read(folder/"result.json")
    for name,key in (("rational.json.gz","rational_sha256"),("evaluations.npz","evaluation_archive_sha256")):
        if sha256((folder/name).read_bytes()).hexdigest()!=report[key]:
            raise ArithmeticError("Source transfer archive digest mismatch")
    transfer = read(folder/"rational.json.gz")
    detail = read(quotient/"joint-quotient.json.gz")
    width = read(quotient/"joint-quotient.json")["full_quotient_dimension"]
    with ZipFile(repository/"data/N4_SU3_j30_original_stages_p1000033.zip") as archive:
        first = sorted(i for f in archive.namelist() if f.startswith("first/")
                       for i in json.loads(archive.read(f))["pivots"])
    if first != transfer["first_image_basis"] or len(first)!=len(set(first)):
        raise ArithmeticError("The rational source coordinates differ from the original image basis")
    # Accumulate the rational functionals separately from each source-target
    # incidence, before their shared first-coordinate contributions are added.
    rows = {}
    zero = tuple(Fraction(0) for _ in range(width))
    for component in detail["components"]:
        for i,d,values in component["rows"]:
            rows[i] = tuple(x+Fraction(v,d) for x,v in zip(rows.get(i,zero),values,strict=True))
    stored = {i:tuple(Fraction(v,d) for v in values) for i,d,values in transfer["nonzero_basis_pairings"]}
    if any(stored.get(i,zero)!=rows.get(i,zero) for i in first) or set(stored)-set(first):
        raise ArithmeticError("A transferred rational value on an original first image is incorrect")
    section = [[Fraction(v) for v in row] for row in transfer["section_rows"]]
    chosen = transfer["section_variables"]
    square = [list(row) for row in zip(*(rows[i] for i in chosen),strict=True)]
    for i in range(width):
        for j in range(width):
            if sum(square[i][k]*section[k][j] for k in range(width)) != (i==j):
                raise ArithmeticError("The proposed rational sections do not give the individual unit conditions")
    determinant = Fraction(1)
    for j in range(width):
        pivot = next(i for i in range(j,width) if square[i][j])
        if pivot!=j:
            square[j],square[pivot] = square[pivot],square[j]
            determinant = -determinant
        determinant *= square[j][j]
        for i in range(j+1,width):
            ratio = square[i][j]/square[j][j]
            square[i] = [a-ratio*b for a,b in zip(square[i],square[j],strict=True)]
    if (determinant!=Fraction(transfer["section_minor_determinant"]) or not determinant
            or determinant!=Fraction(report["section_minor"])
            or determinant.numerator*pow(determinant.denominator,-1,PRIME)%PRIME!=report["section_minor_mod_1000033"]):
        raise ArithmeticError("The independent rational section determinant differs")
    residue = np.zeros((28311,width),dtype=np.int64)
    for i,values in rows.items():
        residue[i] = [(v.numerator%PRIME)*pow(v.denominator,-1,PRIME)%PRIME for v in values]
    reference = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    package = repository/"algorithms/su3_independent_prime_20261118"
    offset = {family:indices(package,2,family) for family in ("first","second_Q1","second_Q0")}
    actions = {1:np.zeros((28311,width),dtype=np.int64),2:np.zeros((77639,width),dtype=np.int64)}
    counts = {1:0,2:0}
    entries = 0
    targets = {1:set(range(13)),2:{12,28,29}}
    with np.load(folder/"evaluations.npz",allow_pickle=False) as f:
        if set(f.files)!={f"e{o}_t{t:02}" for o,tt in targets.items() for t in tt}:
            raise ValueError("Incomplete transfer evaluation inventory")
        for r in reference["targets"]:
            order,t = r["equation"],r["target"]
            if t not in targets[order]:
                continue
            weights = f[f"e{order}_t{t:02}"].astype(np.int64)
            if weights.shape!=(r["coordinates"],width) or np.any(weights<0) or np.any(weights>=PRIME):
                raise ValueError("Invalid transfer evaluation matrix")
            for kind,s,t,n,k,pin in r["matrices"]:
                for j,block in source_rows(native,exact,order,t,kind,s,n,k,pin):
                    i = offset[kind][s]+j
                    sl = slice(i,i+len(block))
                    actions[order][sl] = (actions[order][sl]+block.astype(np.int64)@weights)%PRIME
                counts[order] += 1
                entries += n*k
    if (not np.array_equal(actions[1],residue) or not np.array_equal(actions[2][:28311],residue)
            or np.any(actions[2][28311:])):
        raise ArithmeticError("A transfer covector fails an original classical or quantum column")
    original = package/"runtime/work/sp3-native.nosync"
    first_plan = read(original/"su3_correction_profiles_v1.json")
    second_plan = read(original/"su3_second_correction_profiles_v1.json")
    target_dimension = first_plan["target_dimension"] + sum(
        t["dimension"] for t in second_plan["targets"] if t["index"] in targets[2])
    variable_count = first_plan["source_dimension"] + second_plan["source_dimension"]
    classical = read(quotient/"classical-review.json")["rational_rank"]
    joint = len(first)+classical
    if joint!=report["joint_image_rank"] or len(first)-width!=report["kernel_dimension"]:
        raise ArithmeticError("Inconsistent joint rank or transferred kernel dimension")
    return {"first_basis_columns":len(first),"rational_basis_pairings":len(first)*width,
            "rational_section_pairings":width*width,"rational_section_determinant":str(determinant),
            "distinct_independent_incompatible_first_sources":width,"first_transfer_kernel":len(first)-width,
            "joint_map_rank":joint,"joint_homogeneous_dimension":variable_count-joint,
            "joint_cochain_cokernel":target_dimension-joint,"original_matrices":counts,
            "original_matrix_entries":entries,"original_first_pairings":28311*width,
            "original_second_pairings":77639*width}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("repository","native","exact","quotient","folder","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a = p.parse_args()
    receipt = verify(a.repository,a.native,a.exact,a.quotient,a.folder)
    write(a.out,receipt)
    print(json.dumps(receipt,indent=2))
