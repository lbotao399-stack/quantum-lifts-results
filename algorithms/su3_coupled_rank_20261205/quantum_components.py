"""Compute the quantum images modulo the original second-correction boundaries."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from flint import fmpz_mat, nmod_mat
import numpy as np

from action import PRIME
from eliminate import chunks, directions, inventory
from native_stages import chart
from shared_targets import read, units, write


def quotient(repository, actions, folders, out):
    package = repository/"algorithms/su3_independent_prime_20261118"
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    components, result = [], []
    for folder in folders:
        local = read(folder/"result.json")
        target = local["target"]
        if local["order"] != 2 or local["classical_only"]:
            raise ValueError("Supply complete second-equation charts")
        expected = next(t for t in ref["targets"] if (t["equation"],t["target"]) == (2,target))
        piv, coords = local["pivot_variables"],local["pivot_evaluations"]
        positions = [j for j,i in enumerate(piv) if i < 28311]
        if len(piv) != local["target_dimension"] or not positions:
            raise ValueError("Expected a full coupled image and a nonempty classical cokernel")
        exact = {i:(d,[row[j] for j in positions]) for i,d,row in units(folder,local)}
        matrices = inventory(package,actions,expected,2,target,False)
        restricted = {}
        for block in matrices:
            for start,_,residues in chunks(block):
                restricted.update((i,row) for i,row in enumerate(residues[:,coords].tolist(),start))
        if restricted.keys() != exact.keys():
            raise ArithmeticError("The original action and the rational chart have different incident variables")
        square = nmod_mat([restricted[i] for i in piv],PRIME)
        if int(square.det()) != local["minor_mod_1000033"]:
            raise ArithmeticError("The original pivot minor is different")
        coordinates = nmod_mat([[int(i == j) for j in positions] for i in range(len(piv))],PRIME)
        dual = square.solve(coordinates)
        sources = []
        for kind,source,offset,n,_,_,_ in matrices:
            ids = range(offset,offset+n)
            pairs = [exact[i] for i in ids]
            native = nmod_mat([restricted[i] for i in ids],PRIME)*dual
            reduced = nmod_mat([[v % PRIME * pow(d,-1,PRIME) % PRIME for v in row] for d,row in pairs],PRIME)
            if native != reduced:
                raise ArithmeticError("Original projected quantum coefficients fail their native residue check")
            exact_rank = fmpz_mat([row for _,row in pairs]).rank()
            if kind == "second_Q0":
                if exact_rank:
                    raise ArithmeticError("A classical direction survives the purported quotient")
            else:
                if exact_rank != native.rank():
                    raise ArithmeticError("The original prime does not preserve a component rank")
                components.append({"target":target,"source":source,"offset":offset,"rows":pairs})
            sources.append({"action":kind,"source":source,"variables":n,"rank_in_quotient":exact_rank})
        classical_pivots = [j for j,i in enumerate(piv) if i >= 28311]
        result.append({"target":target,"dimension":len(piv),"classical_rank":len(classical_pivots),
                       "classical_cokernel":len(positions),"native_quantum_pivots":[piv[j] for j in positions],
                       "quotient_rows_checked":len(exact),"sources":sources})
    out.mkdir(parents=True,exist_ok=True)
    path = out/"quantum-components.json.gz"
    write(path,components)
    report = {"targets":result,"components_sha256":sha256(path.read_bytes()).hexdigest()}
    write(out/"quotients.json",report)
    return report


def first_stages(repository, folder):
    archive = repository/"data/N4_SU3_j30_original_stages_p1000033.zip"
    with ZipFile(archive) as z:
        names = sorted(f for f in z.namelist() if f.startswith("first/"))
        charts = [chart(folder/Path(f).stem,json.loads(z.read(f))) for f in names]
    if len(charts) != 13 or sum(len(c["pivots"]) for c in charts) != 18003:
        raise ArithmeticError("The full native first-equation system is required")
    return charts


def independent_minor(array, free):
    matrix = nmod_mat(array.tolist(),PRIME)
    reduced, rank = matrix.rref()
    cols = directions(reduced,rank)
    if not rank:
        return {"rank":0,"components":[],"free_variables":[],"determinant":1}
    row_echelon,_ = nmod_mat(array[:,cols].T.tolist(),PRIME).rref()
    rows = directions(row_echelon,rank)
    det = int(nmod_mat(array[np.ix_(rows,cols)].tolist(),PRIME).det())
    if not det:
        raise ArithmeticError("The original free-coordinate minor vanishes")
    return {"rank":rank,"components":rows,"free_variables":free[cols].tolist(),"determinant":det}


def cancel(repository, folder, inputs, exact, out):
    from native_projection import assemble
    runtime = repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    from exact_blas_rows import matmul_mod
    stages = first_stages(repository,folder)
    variables = 28311
    free = np.setdiff1d(np.arange(variables),np.concatenate([s["pivots"] for s in stages]))
    packet = out/"quantum-components.json.gz"
    if sha256(packet.read_bytes()).hexdigest() != read(out/"quotients.json")["components_sha256"]:
        raise ArithmeticError("Rational quantum-component packet has changed")
    content = read(packet)
    total = sum(len(c["rows"][0][1]) for c in content)
    original = np.zeros((total,variables+1),dtype=np.int32)
    start = 0
    blocks = {}
    for c in content:
        n = len(c["rows"][0][1])
        interval = slice(start,start+n)
        blocks[c["target"],c["source"]] = interval
        for i,(den,row) in enumerate(c["rows"],c["offset"]):
            inv = pow(den,-1,PRIME)
            original[interval,i] = [(v % PRIME)*inv % PRIME for v in row]
        start += n
    reduced = original.copy()
    for stage in stages:
        coef = reduced[:,stage["pivots"]]
        live = np.flatnonzero(np.any(coef,axis=0))
        if not len(live):
            continue
        for j in range(0,len(stage["columns"]),1024):
            cols = stage["columns"][j:j+1024]
            product = matmul_mod(coef[:,live],stage["rows"][live,j:j+1024],PRIME)
            reduced[:,cols] = (reduced[:,cols] - product) % PRIME
    targets = sorted({t for t,_ in blocks})
    residuals = {}
    for t in targets:
        combined = sum(reduced[sl].astype(np.int64) for (target,_),sl in blocks.items() if t == target) % PRIME
        if np.any(combined):
            raise ArithmeticError("A genuine first correction has a nonzero local obstruction")
        residuals[t] = {"homogeneous_pairings":len(combined)*len(free),"particular_pairings":len(combined)}
    tests = []
    for (t,s),sl in blocks.items():
        response = reduced[sl][:,free]
        tests.append({"target":t,"source":s,"dimension":len(response),**independent_minor(response,free)})
    selected = sorted({i for v in tests for i in v["free_variables"]})
    # Back-substitute actual homogeneous directions and test all original first
    # equations, independently of the preceding forward action on covectors.
    directions_array = np.zeros((variables,len(selected)),dtype=np.int32)
    directions_array[selected,np.arange(len(selected))] = 1
    for stage in reversed(stages):
        mat,cols = stage["rows"],stage["columns"]
        for j in range(0,len(mat),128):
            rows = mat[j:j+128,:-1]
            directions_array[stage["pivots"][j:j+128]] = -matmul_mod(rows,directions_array[cols[:-1]],PRIME) % PRIME
    observed = matmul_mod(original[:,:-1],directions_array,PRIME)
    if not np.array_equal(observed,reduced[:,selected]):
        raise ArithmeticError("Forward covectors and independently reconstructed homogeneous directions disagree")
    coordinates = 0
    for t in range(13):
        A,ids,right,_ = assemble(repository,inputs/f"target-{t:02}",t,exact,1,stream=True)
        for i in range(0,len(right),128):
            if np.any(matmul_mod(A[i:i+128],directions_array[ids],PRIME)):
                raise ArithmeticError("A proposed homogeneous variation fails an original evaluation")
        coordinates += len(right)
    result = {"prime":PRIME,"first_variables":variables,"first_rank":18003,"first_free":len(free),
              "total_quotient_dimension":sum(v["particular_pairings"] for v in residuals.values()),
              "sum_of_components":residuals,"individual_components":tests,"selected_native_directions":selected,
              "direct_native_homogeneous_evaluations":coordinates*len(selected)}
    write(out/"cancellations.json",result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    mode = p.add_subparsers(dest="mode",required=True)
    q = mode.add_parser("quotients")
    q.add_argument("--actions",type=Path,required=True)
    q.add_argument("--charts",type=Path,nargs="+",required=True)
    k = mode.add_parser("cancel")
    for arg in ("stages","inputs","exact"):
        k.add_argument("--"+arg,type=Path,required=True)
    a = p.parse_args()
    result = (quotient(a.repository,a.actions,a.charts,a.out) if a.mode == "quotients"
              else cancel(a.repository,a.stages,a.inputs,a.exact,a.out))
    print(json.dumps(result,indent=2))
