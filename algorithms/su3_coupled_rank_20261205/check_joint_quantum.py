"""Check all simultaneous SU(3) compatibility conditions on the original native maps."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import nmod_mat
import numpy as np

from action import PRIME
from check_projection import indices
from check_native_stages import source_rows
from quantum_components import first_stages
from shared_targets import read, write


def verify(repository,native,exact,stages,folder):
    packet = folder/"joint-quotient.json.gz"
    receipt = read(folder/"joint-quotient.json")
    if sha256(packet.read_bytes()).hexdigest() != receipt["data_sha256"]:
        raise ValueError("Changed rational quotient packet")
    data = read(packet)
    dim = receipt["full_quotient_dimension"]
    package = repository/"algorithms/su3_independent_prime_20261118"
    refs = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    original = {m["target"]:m for m in refs["targets"] if m["equation"] == 2}
    offsets = {k:indices(package,2,k) for k in ("second_Q1","second_Q0")}
    combined = np.zeros((77639,dim),dtype=np.int64)
    matrices = 0
    for ev in data["evaluations"]:
        t = ev["target"]
        tests = ev["evaluations"]
        selected = ev["pivot_variables"]
        cols = ev["conditions"]
        expected = original[t]
        weight = [[0]*len(cols) for _ in selected]
        for i,row in ev["pivot_pairings"]:
            weight[i] = [row[h] for h in cols]
        # Re-read uneliminated production rows, retaining only the evaluations
        # actually used by each rational functional.
        blocks = []
        coordinate_rows = {}
        for kind,s,target,n,k,digest in expected["matrices"]:
            offset = offsets[kind][s]
            a = np.empty((n,len(tests)),dtype=np.int32)
            for start,rows in source_rows(native,exact,2,target,kind,s,n,k,digest):
                a[start:start+len(rows)] = rows[:,tests]
            coordinate_rows.update(enumerate(a,offset))
            blocks.append((offset,a))
            matrices += 1
        basis = nmod_mat([coordinate_rows[i].tolist() for i in selected],PRIME)
        dual = basis.solve(nmod_mat(weight,PRIME))
        for offset,a in blocks:
            values = np.asarray((nmod_mat(a.tolist(),PRIME)*dual).tolist(),dtype=np.int64)
            combined[np.ix_(np.arange(offset,offset+len(a)),cols)] += values
    combined %= PRIME
    rational = {i:[Fraction(v,d) for v in row] for i,d,row in data["first_coefficients"]}
    summed = {}
    for component in data["components"]:
        for i,d,row in component["rows"]:
            totals = summed.setdefault(i,[Fraction(0)]*dim)
            for h,v in enumerate(row):
                totals[h] += Fraction(v,d)
    if summed != rational:
        raise ArithmeticError("Rational source contributions disagree across profiles")
    raw = np.zeros_like(combined[:28311])
    for i,row in rational.items():
        raw[i] = [v.numerator*pow(v.denominator,-1,PRIME)%PRIME for v in row]
    if np.any(combined[28311:]) or not np.array_equal(raw,combined[:28311]):
        raise ArithmeticError("Original quantum or classical action differs from the exact quotient")
    minor = receipt["quantum_minor_mod_1000033"]
    det = int(nmod_mat(raw[minor["free_variables"]].T.tolist(),PRIME).det())
    if det != minor["determinant"] or not det:
        raise ArithmeticError("The original quantum sources fail to span the common quotient")
    sys.path.insert(0,str(package/"runtime/work/sp3-native.nosync"))
    import sp_environment
    from exact_blas_rows import matmul_mod
    reduced = np.column_stack((raw.T,np.zeros(dim,dtype=np.int64)))
    results = []
    for stage in first_stages(repository,stages):
        piv,cols,R = stage["pivots"],stage["columns"],stage["rows"]
        coeff = reduced[:,piv]
        nz = np.flatnonzero(np.any(coeff,axis=0))
        if len(nz):
            for j in range(0,len(cols),1024):
                piece = cols[j:j+1024]
                reduced[:,piece] = (reduced[:,piece]-matmul_mod(coeff[:,nz],R[nz,j:j+1024],PRIME))%PRIME
        support = np.flatnonzero(np.any(reduced[:,:-1],axis=0))
        rank = nmod_mat(reduced[:,support].tolist(),PRIME).rank() if len(support) else 0
        results.append({"remaining_rank":rank,"remaining_native_indices":len(support),
                        "nonzero_affine_entries":int(np.count_nonzero(reduced[:,-1]))})
    if np.any(reduced):
        raise ArithmeticError("A simultaneous obstruction survives the full first equation")
    return {"prime":PRIME,"native_matrices":matrices,"first_variables":28311,"second_variables":49328,
            "classical_image_rank":sum(len(e["pivot_variables"]) for e in data["evaluations"])-dim,
            "cokernel":dim,"independent_quantum_minor":det,
            "original_first_coordinate_pairings":28311*dim,"original_second_coordinate_pairings":49328*dim,
            "homogeneous_first_pairings":10308*dim,"particular_first_pairings":dim,"first_stage_reductions":results}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repository","native","exact","stages","folder","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    report=verify(a.repository,a.native,a.exact,a.stages,a.folder)
    write(a.out,report)
    print(json.dumps(report,indent=2))
