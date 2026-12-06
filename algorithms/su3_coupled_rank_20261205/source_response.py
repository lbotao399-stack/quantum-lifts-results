"""Solve a variable native right-hand side in the original streamed SU(3) elimination."""
import argparse
import fcntl
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from action import PRIME, npy_digest
from native_projection import assemble, save_array
from native_stages import chart, digest, inverse_square, reduce_strip, substitutions
from quantum_components import independent_minor
from shared_targets import read, write


def selected_rows(action, evaluations):
    out = np.empty((len(evaluations),action.shape[1]),dtype=np.int32)
    for start,block in action.blocks:
        out[:,start:start+len(block)] = block[:,evaluations].T
    return out


def back_substitute(stages, constants, values):
    from exact_blas_rows import matmul_mod
    result = values.copy()
    for stage in stages:
        result[stage["pivots"]] = 0
    for stage,constant in reversed(list(zip(stages,constants,strict=True))):
        R = stage["rows"]
        cols = stage["columns"][:-1]
        for start in range(0,len(R),128):
            stop = min(len(R),start+128)
            result[stage["pivots"][start:stop]] = (
                constant[start:stop]-matmul_mod(R[start:stop,:-1],result[cols],PRIME)) % PRIME
    return result


def pivot_inverse(folder, action, ids, previous, stage, evaluation, variables, determinant):
    from exact_blas_rows import matmul_mod
    folder.mkdir(parents=True,exist_ok=True)
    path = folder/"inverse.npy"
    signature = {"pivots":stage["pivots"].tolist(),"selected_evaluations":evaluation.tolist(),
                 "determinant":determinant,"prime":PRIME,
                 "chart_sha256":stage["chart_sha256"]}
    receipt = folder/"inverse.json"
    if receipt.is_file():
        r = read(receipt)
        if r["inputs"] != signature or digest(path) != r["inverse_sha256"]:
            raise ArithmeticError("The inverse checkpoint differs from its selected original minor")
        return np.load(path,mmap_mode="r",allow_pickle=False)
    columns, operations = substitutions(ids,previous,variables)
    original = np.searchsorted(columns,ids)
    pv = np.searchsorted(columns,stage["pivots"])
    square = np.empty((len(pv),len(pv)),dtype=np.int32)
    for i in range(0,len(evaluation),64):
        e = evaluation[i:i+64]
        rows = selected_rows(action,e)
        square[i:i+len(e)] = reduce_strip(rows,np.zeros(len(e),dtype=np.int32),original,
                                            len(columns),operations)[:,pv]
    if len(evaluation):
        inverse,det = inverse_square(square)
    else:
        inverse,det = square,1
    if det != determinant:
        raise ArithmeticError("The reconstructed Schur complement has a different determinant")
    for i in range(0,len(square),64):
        prod = matmul_mod(square[i:i+64],inverse,PRIME)
        prod[np.arange(len(prod)),np.arange(i,i+len(prod))] -= 1
        if np.any(prod):
            raise ArithmeticError("The evaluation minor and inverse do not multiply to the identity")
    save_array(path,inverse)
    write(receipt,{"inputs":signature,"inverse_sha256":digest(path)})
    return inverse


def action_on(action, vector):
    # The largest dot product contains at most 77639 terms, all below p^2.
    if action.shape[1]*(PRIME-1)**2 >= 2**63:
        raise OverflowError("The integer dot product is too long")
    out = np.empty((action.shape[0],vector.shape[1]),dtype=np.int64)
    for i in range(0,len(out),64):
        out[i:i+64] = action[i:i+64].astype(np.int64) @ vector % PRIME
    return out


def run(repository,native,exact,charts,cache,out,count,supplied=None,free_path=None):
    if not 1 <= count <= 50:
        raise ValueError("Select one to fifty production stages")
    base = repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(base))
    import sp_environment
    from exact_blas_rows import matmul_mod
    variables = 28311 if count <= 13 else 77639
    native_indices = np.arange(variables,dtype=np.int64)
    planted = (native_indices**2+5*native_indices+7)%PRIME
    if supplied is None:
        width = 4
        sources = {}
    else:
        with np.load(supplied,allow_pickle=False) as f:
            sources = {k:f[k] for k in f.files}
        widths = {a.shape[1] for a in sources.values() if a.ndim == 2}
        if len(widths) != 1 or any(a.ndim != 2 for a in sources.values()):
            raise ValueError("Use one two-dimensional array per target with a common right-hand-side count")
        width = widths.pop()
        if width < 1:
            raise ValueError("An empty right-hand side was supplied")
    stages, constants, reports, selected = [],[],[],[]
    zero = np.zeros((variables,width),dtype=np.int64)
    archive = repository/"data/N4_SU3_j30_original_stages_p1000033.zip"
    keys = []
    with ZipFile(archive) as z:
        names = sorted(n for n in z.namelist() if n.startswith(("first/","second/")))[:count]
        for name in names:
            order = 1 if name.startswith("first/") else 2
            rec = json.loads(z.read(name))
            t = rec["manifest"]["target"]
            key = f"e{order}_t{t:02}"
            keys.append(key)
            relative = Path(Path(name).stem) if order == 1 else Path(name).with_suffix("")
            folder = charts/relative
            status = read(folder/"verified.json")
            current = chart(folder,rec)
            current["columns"][-1] = variables
            current["chart_sha256"] = rec["rows_sha256"]
            evals = np.asarray(status["selected_evaluations"],dtype=np.int64)
            A,ids,b,_ = assemble(repository,native/(f"target-{t:02}" if order==1 else f"second-target-{t:02}"),
                                 t,exact,order,stream=True)
            if supplied is None:
                right = np.zeros((len(b),4),dtype=np.int64)
                for j,pair in enumerate(((1,9),(1,12),(2,31))):
                    if (order,t) == pair:
                        right[:,j] = b
                right[:,3:] = action_on(A,planted[ids,None])
                sources[key] = right
            else:
                if key not in sources:
                    raise ValueError("The source archive lacks "+key)
                right = sources[key]
                if (right.shape != (len(b),width) or right.dtype.kind not in "iu"
                        or np.any(right >= PRIME) or np.any(right < 0)):
                    raise ValueError("A source array uses a different native evaluation space")
                right = right.astype(np.int64,copy=False)
                sources[key] = right
            # At this stage all as-yet unsolved variables are zero. Later
            # back-substitution restores their effect on earlier pivots.
            prior = back_substitute(stages,constants,zero)
            inv = pivot_inverse(cache/relative,A,ids,stages,current,evals,variables,status["minor"])
            rhs = right[evals].astype(np.int64)
            for j in range(0,len(evals),64):
                rows = selected_rows(A,evals[j:j+64])
                rhs[j:j+len(rows)] = (rhs[j:j+len(rows)]-rows.astype(np.int64) @ prior[ids]) % PRIME
            constant = matmul_mod(inv,rhs,PRIME) if len(evals) else np.empty((0,width),dtype=np.int64)
            constants.append(constant)
            selected.append(evals)
            stages.append(current)
            reports.append({"order":order,"target":t,"rank_increment":len(evals),"determinant":status["minor"]})
            print("solved",len(stages),order,t,len(evals),flush=True)
            del A
    if set(keys) != sources.keys():
        raise ValueError("The source archive includes targets outside the requested calculation")
    all_pivots = np.concatenate([st["pivots"] for st in stages])
    free = np.setdiff1d(native_indices,all_pivots)
    if supplied is None:
        zero[free,3] = planted[free]
    elif free_path:
        values = np.load(free_path,allow_pickle=False)
        if values.shape != (len(free),width) or values.dtype.kind not in "iu" or np.any(values<0) or np.any(values>=PRIME):
            raise ValueError("Supply a residue matrix on all free coordinates in increasing original order")
        zero[free] = values
    solution = back_substitute(stages,constants,zero)
    if supplied is None and not np.array_equal(solution[:,3],planted):
        raise ArithmeticError("The independent native source did not reconstruct its planted coefficients")
    residuals = {}
    for key,rep,evaluations in zip(keys,reports,selected,strict=True):
        o,t = rep["order"],rep["target"]
        A,ids,_,_ = assemble(repository,native/(f"target-{t:02}" if o==1 else f"second-target-{t:02}"),
                             t,exact,o,stream=True)
        residuals[key] = (sources[key]-action_on(A,solution[ids])) % PRIME
        if np.any(residuals[key][evaluations]):
            raise ArithmeticError("A selected original equation fails its prescribed right-hand side")
    remainder = np.vstack(list(residuals.values()))
    if supplied is None and (np.any(remainder[:,3]) or np.any(remainder[:,:3].sum(axis=1)%PRIME)):
        raise ArithmeticError("A soluble original source failed the direct native residual test")
    # A nonzero entry is a separating functional on the augmented system:
    # evaluate this original row after imposing the selected independent rows.
    minor = independent_minor(remainder.T,np.arange(len(remainder),dtype=np.int64))
    out.mkdir(parents=True,exist_ok=True)
    save_array(out/"solution.npy",solution.astype("<u4"))
    np.savez_compressed(out/"residuals.npz",**{k:v.astype("<u4") for k,v in residuals.items()})
    answer = {"prime":PRIME,"variables":variables,"rank":len(all_pivots),"free":len(free),
              "evaluation_coordinates":len(remainder),"input_count":width,"stages":reports,
              "rank_of_input_obstructions":minor,"nonzero_residuals":np.count_nonzero(remainder,axis=0).tolist(),
              "solution_sha256":digest(out/"solution.npy"),
              "residual_sha256":{k:npy_digest(v.astype("<u4")) for k,v in residuals.items()}}
    if supplied is None:
        answer["original_particular_sha256"] = npy_digest((solution[:,:3].sum(axis=1)%PRIME).astype("<u4"))
        answer["planted_coordinates_recovered"] = len(planted)
    write(out/"result.json",answer)
    return answer


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for argument in ("repository","native","exact","charts","cache","out"):
        p.add_argument("--"+argument,type=Path,required=True)
    p.add_argument("--count",type=int,required=True)
    p.add_argument("--sources",type=Path,help="NPZ of residue matrices keyed by e1_t00 through e2_t36")
    p.add_argument("--free",type=Path,help="Residues on free coordinates of the supplied sources")
    a=p.parse_args()
    if a.free and not a.sources:
        p.error("Supply the requested sources with a free-coordinate assignment")
    a.cache.mkdir(parents=True,exist_ok=True)
    with (a.cache/".response.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        answer=run(a.repository,a.native,a.exact,a.charts,a.cache,a.out,a.count,a.sources,a.free)
    print(json.dumps({k:v for k,v in answer.items() if k not in ("stages","residual_sha256")},indent=2))
