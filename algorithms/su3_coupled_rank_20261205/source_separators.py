"""Express omitted SU(3) evaluations as covectors on the original right-hand sides."""
import argparse
import json
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np

from action import PRIME
from native_projection import assemble
from native_stages import chart, digest
from shared_targets import read, write


def reduction_coefficients(forms, stages):
    """Expand variable-space covectors in the normalized triangular rows."""
    from exact_blas_rows import matmul_mod
    residual = forms.copy()
    coefficients = []
    for st in stages:
        weights = residual[:,st["pivots"]]
        coefficients.append(weights.copy())
        live = np.flatnonzero(np.any(weights,axis=0))
        if len(live):
            for j in range(0,len(st["columns"])-1,1024):
                end = min(j+1024,len(st["columns"])-1)
                columns = st["columns"][j:end]
                residual[:,columns] = (residual[:,columns]-
                    matmul_mod(weights[:,live],st["rows"][live,j:end],PRIME))%PRIME
    return coefficients,residual


def original_forms(action,ids,evaluations,weights,variables):
    """Pull a linear combination of selected evaluations back to all original variables."""
    if len(evaluations)*(PRIME-1)**2 >= 2**63:
        raise OverflowError("The original evaluation dot product exceeds int64")
    result = np.zeros((len(weights),variables),dtype=np.int64)
    for start,block in action.blocks:
        result[:,ids[start:start+len(block)]] = (
            weights @ block[:,evaluations].astype(np.int64).T)%PRIME
    return result


def read_stages(repository,charts,cache,count):
    if not 1 <= count <= 50:
        raise ValueError("Select between one and fifty original stages")
    records = []
    with ZipFile(repository/"data/N4_SU3_j30_original_stages_p1000033.zip") as archive:
        names = sorted(k for k in archive.namelist() if k.startswith(("first/","second/")))[:count]
        for name in names:
            order = 1 if name.startswith("first/") else 2
            path = Path(Path(name).stem) if order == 1 else Path(name).with_suffix("")
            rec = json.loads(archive.read(name))
            stage = chart(charts/path,rec)
            status = read(charts/path/"verified.json")
            cached = read(cache/path/"inverse.json")
            signature = {"pivots":stage["pivots"].tolist(),"selected_evaluations":status["selected_evaluations"],
                         "determinant":status["minor"],"prime":PRIME,"chart_sha256":rec["rows_sha256"]}
            inverse = cache/path/"inverse.npy"
            if cached["inputs"] != signature or digest(inverse) != cached["inverse_sha256"]:
                raise ValueError("The original selected minor and cached inverse differ")
            stage.update(order=order,target=rec["manifest"]["target"],width=status["evaluations"],
                         selected=np.asarray(status["selected_evaluations"],dtype=np.int64),
                         inverse=np.load(inverse,mmap_mode="r",allow_pickle=False))
            records.append(stage)
    return records


def selected_combination(forms,stages,action):
    """Solve the adjoint problem in the selected original rows, in reverse block order."""
    from exact_blas_rows import matmul_mod
    weights,remainder = reduction_coefficients(forms,stages)
    if np.any(remainder):
        raise ValueError("The requested variable-space covector lies outside the known row span")
    original = []
    for j in reversed(range(len(stages))):
        st = stages[j]
        w = weights[j]
        if not np.any(w):
            original.append(np.zeros_like(w))
            continue
        selected = matmul_mod(w,st["inverse"],PRIME).astype(np.int64)
        matrix,ids = action(st)
        raw = original_forms(matrix,ids,st["selected"],selected,forms.shape[1])
        previous,remaining = reduction_coefficients(raw,stages[:j])
        del matrix
        # The normalized part left after the previous stages is exactly
        # the current coefficient times the current echelon rows.
        for k in range(0,len(st["columns"])-1,1024):
            end = min(k+1024,len(st["columns"])-1)
            cols = st["columns"][k:end]
            remaining[:,cols] = (remaining[:,cols]-matmul_mod(w,st["rows"][:,k:end],PRIME))%PRIME
        if np.any(remaining):
            raise ArithmeticError("The adjoint solve fails the current original minor")
        for k,part in enumerate(previous):
            weights[k] = (weights[k]-part)%PRIME
        original.append(selected)
    return original[::-1]


def separators(repository,native,exact,charts,cache,response,count,requested):
    runtime = repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    stages = read_stages(repository,charts,cache,count)
    variables = 28311 if count <= 13 else 77639
    bounds = np.cumsum([0]+[st["width"] for st in stages])
    selected_rows = np.concatenate([bounds[j]+st["selected"] for j,st in enumerate(stages)])
    if requested is None:
        receipt = read(response/"result.json")
        if len(receipt["stages"]) != count or receipt["evaluation_coordinates"] != bounds[-1]:
            raise ValueError("The input response covers a different stage sequence")
        requested = list(receipt["rank_of_input_obstructions"]["free_variables"])
        final = np.setdiff1d(np.arange(bounds[-2],bounds[-1]),selected_rows)
        if len(final) and int(final[0]) not in requested:
            requested.append(int(final[0]))
    if not requested or len(set(requested)) != len(requested) or any(
            not 0 <= index < bounds[-1] or index in selected_rows for index in requested):
        raise ValueError("Supply distinct omitted original evaluation indices")
    anchors = np.asarray(requested,dtype=np.int64)
    def action(st):
        order,t = st["order"],st["target"]
        sub = f"target-{t:02}" if order == 1 else f"second-target-{t:02}"
        matrix,ids,_,_ = assemble(repository,native/sub,t,exact,order,stream=True)
        return matrix,ids
    forms = np.zeros((len(anchors),variables),dtype=np.int64)
    for j,st in enumerate(stages):
        which = np.flatnonzero((bounds[j]<=anchors) & (anchors<bounds[j+1]))
        if len(which):
            matrix,ids = action(st)
            identity = np.eye(len(which),dtype=np.int64)
            forms[which] = original_forms(matrix,ids,anchors[which]-bounds[j],identity,variables)
            del matrix
    original = selected_combination(forms,stages,action)
    covectors = []
    for i,anchor in enumerate(anchors):
        terms = [[int(anchor),1]]
        for j,st in enumerate(stages):
            for k in np.flatnonzero(original[j][i]):
                terms.append([int(bounds[j]+st["selected"][k]),int((-original[j][i,k])%PRIME)])
        covectors.append({"distinguished_evaluation":int(anchor),"terms":sorted(terms)})
    return {"prime":PRIME,"stages":count,"variables":variables,"native_evaluations":int(bounds[-1]),
            "rank":len(selected_rows),"dimension_of_evaluation_cokernel":int(bounds[-1])-len(selected_rows),
            "targets":[[st["order"],st["target"],st["width"]] for st in stages],"covectors":covectors}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("repository","native","exact","charts","cache","response","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--count",type=int,required=True)
    p.add_argument("--evaluations",nargs="+",type=int)
    a = p.parse_args()
    result = separators(a.repository,a.native,a.exact,a.charts,a.cache,a.response,a.count,a.evaluations)
    write(a.out,result)
    print([(c["distinguished_evaluation"],len(c["terms"])) for c in result["covectors"]])
