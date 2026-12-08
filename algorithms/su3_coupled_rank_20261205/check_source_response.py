"""Check primal solutions and separating covectors directly on every original SU(3) matrix."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
from zipfile import ZipFile

from flint import nmod_mat
import numpy as np

from action import PRIME, npy_digest
from check_native_stages import source_rows
from check_projection import indices
from shared_targets import read, write


def verify(repository,native,exact,charts,response,packet,sources=None,free_values=None):
    data = read(packet)
    result = read(response/"result.json")
    count = data["stages"]
    if data["prime"] != PRIME or result["prime"] != PRIME or count != len(result["stages"]):
        raise ValueError("Incompatible original field or stage counts")
    variables = 28311 if count <= 13 else 77639
    width = result["input_count"]
    path = response/"solution.npy"
    with path.open("rb") as stream:
        if file_digest(stream,"sha256").hexdigest() != result["solution_sha256"]:
            raise ArithmeticError("Changed primal coefficients")
    raw = np.load(path,allow_pickle=False)
    if raw.shape != (variables,width) or raw.dtype != np.dtype("<u4") or np.any(raw>=PRIME):
        raise ValueError("Invalid primal coefficient array")
    coefficients = raw.astype(np.int64)
    package = repository/"algorithms/su3_independent_prime_20261118"
    controls = {(r["equation"],r["target"]):r for r in
                read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")["targets"]}
    offsets = {kind:indices(package,2,kind) for kind in ("first","second_Q0","second_Q1")}
    target_stages,pivots,selected = [],[],[]
    with ZipFile(repository/"data/N4_SU3_j30_original_stages_p1000033.zip") as archive:
        names = sorted(k for k in archive.namelist() if k.startswith(("first/","second/")))[:count]
        start = 0
        for name in names:
            st = json.loads(archive.read(name))
            order = 1 if name.startswith("first/") else 2
            t = st["manifest"]["target"]
            folder = charts/(Path(name).stem if order==1 else Path(name).with_suffix(""))
            coords = read(folder/"verified.json")["selected_evaluations"]
            size = controls[order,t]["coordinates"]
            if len(set(coords)) != len(st["pivots"]) or any(not 0<=j<size for j in coords):
                raise ValueError("Incomplete independent original row selections")
            pivots.extend(st["pivots"])
            selected.extend(start+j for j in coords)
            target_stages.append((order,t,size))
            start += size
    if (target_stages != list(map(tuple,data["targets"])) or len(set(pivots)) != len(pivots)
            or result["rank"] != len(pivots) or data["rank"] != len(pivots)
            or start != data["native_evaluations"] or data["dimension_of_evaluation_cokernel"]!=start-len(pivots)):
        raise ArithmeticError("The primal and dual spaces use different original charts")
    free = np.setdiff1d(np.arange(variables),pivots)
    anchors = np.asarray([v["distinguished_evaluation"] for v in data["covectors"]],dtype=np.int64)
    if len(set(anchors)) != len(anchors) or set(anchors)&set(selected) or np.any(anchors<0) or np.any(anchors>=start):
        raise ValueError("Invalid omitted original rows")
    covectors = np.zeros((start,len(anchors)),dtype=np.int64)
    for i,v in enumerate(data["covectors"]):
        terms = dict(v["terms"])
        if len(terms)!=len(v["terms"]) or any(not 0<=j<start or not 0<c<PRIME for j,c in terms.items()):
            raise ValueError("Invalid coefficient on an original evaluation")
        for j,c in terms.items():
            covectors[j,i] = c
    complement = np.setdiff1d(np.arange(start),selected)
    if (not np.array_equal(covectors[anchors],np.eye(len(anchors),dtype=np.int64))
            or np.any(covectors[np.setdiff1d(complement,anchors)])):
        raise ArithmeticError("The covectors fail their normalizations on the omitted evaluations")
    if sources is None:
        if width!=4:
            raise ValueError("The four original control columns are required")
        u = np.arange(variables,dtype=np.int64)
        planted = (u*u+5*u+7)%PRIME
        if np.any(coefficients[free,:3]) or not np.array_equal(coefficients[:,3],planted):
            raise ArithmeticError("The independent planted vector or free coordinates differ")
        inputs = None
        coeffs = np.column_stack((coefficients,planted))
    else:
        with np.load(sources,allow_pickle=False) as f:
            inputs = {k:f[k].astype(np.int64) for k in f.files}
        prescribed = np.load(free_values,allow_pickle=False) if free_values else np.zeros((len(free),width),dtype=np.int64)
        if not np.array_equal(coefficients[free],prescribed):
            raise ArithmeticError("The prescribed free assignments differ")
        coeffs = coefficients
    left = np.zeros((variables,len(anchors)),dtype=np.int64)
    pairings = np.zeros((len(anchors),width),dtype=np.int64)
    residuals = []
    sizes,entries,matrices = 0,0,0
    keys = {f"e{o}_t{t:02}" for o,t,_ in target_stages}
    with np.load(response/"residuals.npz",allow_pickle=False) as saved:
        if set(saved.files)!=keys or (inputs is not None and set(inputs)!=keys):
            raise ValueError("Incomplete native target inventory")
        for order,t,size in target_stages:
            expected = controls[order,t]
            key = f"e{order}_t{t:02}"
            tests = covectors[sizes:sizes+size]
            image = np.zeros((size,coeffs.shape[1]),dtype=np.int64)
            for kind,s,target,n,k,pin in expected["matrices"]:
                if (target,k)!=(t,size):
                    raise ValueError("Changed native matrix incidence")
                for j,block in source_rows(native,exact,order,t,kind,s,n,k,pin):
                    i = offsets[kind][s]+j
                    rows = block.astype(np.int64)
                    span = slice(i,i+len(rows))
                    image = (image + rows.T @ coeffs[span])%PRIME
                    left[span] = (left[span]+rows @ tests)%PRIME
                matrices += 1
                entries += n*k
            if inputs is None:
                rhs = np.zeros((size,width),dtype=np.int64)
                pairs = [(1,9),(1,12),(2,31)]
                if (order,t) in pairs:
                    record = read(Path(__file__).with_name("data")/"native-rhs"/f"{order}-{t}.json.gz")
                    denominator = pow(record["denominator"],-1,PRIME)
                    rhs[:,pairs.index((order,t))] = [(v%PRIME)*denominator%PRIME for v in record["numerators"]]
                if npy_digest(rhs[:,:3].sum(axis=1).astype("<u4"))!=expected["rhs_sha256"]:
                    raise ArithmeticError("The independent native right-hand side changed")
                rhs[:,3] = image[:,-1]
            else:
                rhs = inputs[key]
            difference = (rhs-image[:,:width])%PRIME
            recorded = saved[key]
            if npy_digest(recorded)!=result["residual_sha256"][key] or not np.array_equal(difference,recorded):
                raise ArithmeticError("Original variable-row substitution gives different residuals")
            residuals.append(difference)
            pairings = (pairings+tests.T@rhs)%PRIME
            sizes += size
    residual = np.vstack(residuals)
    if np.any(left) or np.any(residual[selected]) or not np.array_equal(pairings,residual[anchors]):
        raise ArithmeticError("A claimed separating functional fails the original equations")
    minor = result["rank_of_input_obstructions"]
    rank = nmod_mat(residual.T.tolist(),PRIME).rank()
    square = residual[np.ix_(minor["free_variables"],minor["components"])]
    determinant = int(nmod_mat(square.tolist(),PRIME).det()) if rank else 1
    if (rank,determinant)!=(minor["rank"],minor["determinant"]):
        raise ArithmeticError("The native residual rank or selected source minor differs")
    return {"prime":PRIME,"stages":count,"native_variables":variables,"original_evaluations":sizes,
            "original_matrix_entries":entries,"original_matrices":matrices,"verified_primal_entries":sizes*width,
            "verified_dual_zero_entries":variables*len(anchors),"selected_equation_zero_entries":len(selected)*width,
            "prescribed_free_entries":len(free)*width,"distinguished_evaluations":anchors.tolist(),
            "covector_pairings_with_native_sources":pairings.tolist(),"rank_of_source_obstructions":int(rank),
            "source_minor_mod_1000033":determinant,"residual_support":np.count_nonzero(residual,axis=0).tolist()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("repository","native","exact","charts","response","packet","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--sources",type=Path)
    p.add_argument("--free",type=Path)
    a = p.parse_args()
    if a.free and not a.sources:
        p.error("Free coordinates require the corresponding source archive")
    receipt = verify(a.repository,a.native,a.exact,a.charts,a.response,a.packet,a.sources,a.free)
    write(a.out,receipt)
    print(json.dumps(receipt,indent=2))
