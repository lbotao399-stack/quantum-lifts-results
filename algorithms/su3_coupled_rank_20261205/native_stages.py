"""Recover successive production charts from native actions in the requested pivot gauge."""
import argparse
import fcntl
from hashlib import file_digest
from io import BytesIO
import json
from pathlib import Path
import sys
from zipfile import ZipFile

from flint import nmod_mat
import numpy as np

from action import PRIME
from contracted import load_vector
from native_projection import assemble, save_array
from shared_targets import read, write


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def substitutions(ids, previous, variables):
    """Restrict earlier triangular substitutions to variables reachable from this target."""
    active = set(map(int, ids)) | {variables}
    used = []
    for stage in previous:
        piv = stage["pivots"]
        hit = np.asarray([i for i, p in enumerate(piv) if p in active], dtype=np.int64)
        if not len(hit):
            continue
        columns = stage["columns"]
        used.append((piv[hit], columns, stage["rows"], hit))
        active.update(map(int, columns))
    all_columns = np.asarray(sorted(active), dtype=np.int64)
    operations = [(np.searchsorted(all_columns, piv), np.searchsorted(all_columns, col), rows, hit)
                  for piv, col, rows, hit in used]
    return all_columns, operations


def reduce_strip(native, right, original, width, operations):
    from exact_blas_rows import matmul_mod
    out = np.zeros((len(right), width), dtype=np.int32)
    out[:, original] = native
    out[:, -1] = right
    for piv, cols, rows, selected in operations:
        coefficients = out[:, piv]
        live = np.flatnonzero(np.any(coefficients, axis=0))
        if not len(live):
            continue
        weights = np.ascontiguousarray(coefficients[:, live])
        for start in range(0, len(cols), 1024):
            stop = min(len(cols), start+1024)
            dest = cols[start:stop]
            correction = matmul_mod(weights, rows[selected[live], start:stop], PRIME)
            out[:, dest] = (out[:, dest] - correction) % PRIME
        if np.any(out[:, piv]):
            raise ArithmeticError("An earlier native pivot survived its substitution")
    return out


def independent_evaluations(matrix):
    from bounded_flint_rref import rref
    echelon, _ = rref(np.ascontiguousarray(matrix.T), PRIME)
    return np.asarray([int(np.flatnonzero(row)[0]) for row in echelon], dtype=np.int64)


def inverse_square(values):
    size = len(values)
    square = nmod_mat(size, size, PRIME)
    for i, row in enumerate(values):
        for j, entry in enumerate(row):
            square[i,j] = int(entry)
    determinant = int(square.det())
    if not determinant:
        raise ArithmeticError("The independently selected evaluation minor is singular")
    inverse = square.inv()
    out = np.empty((size,size), dtype=np.int32)
    for i in range(size):
        out[i] = np.fromiter((int(inverse[i,j]) for j in range(size)), dtype=np.int32, count=size)
    return out, determinant


def recover(native, ids, rhs, previous, record, variables, batch):
    """Interpolate on a verified native minor and test every omitted evaluation and column."""
    from exact_blas_rows import matmul_mod
    columns, ops = substitutions(ids, previous, variables)
    original = np.searchsorted(columns, ids)
    pivots = np.asarray(record["pivots"], dtype=np.int64)
    if (len(pivots) != record["rank"] or np.any(np.diff(pivots) <= 0)
            or not np.all(np.isin(pivots, columns[:-1]))):
        raise ValueError("Malformed requested native pivot gauge")
    piv = np.searchsorted(columns, pivots)
    def reduced(start,stop):
        return reduce_strip(native[start:stop],rhs[start:stop],original,len(columns),ops)

    checked = len(rhs)*len(columns)
    if not len(piv):
        if any(np.any(reduced(i,min(i+batch,len(rhs)))) for i in range(0,len(rhs),batch)):
            raise ArithmeticError("The empty stage has a nonzero equation")
        return np.empty((0,1),dtype=np.int32), columns[-1:], [], 1, checked

    # First select evaluation indices using only coefficients of the requested
    # pivot variables. The remaining columns are consumed in bounded strips.
    candidate = np.empty((len(rhs),len(piv)),dtype=np.int32)
    available = 0
    limit = min(len(rhs),len(piv)+16)
    while True:
        for start in range(available,limit,batch):
            stop = min(limit,start+batch)
            candidate[start:stop] = reduced(start,stop)[:,piv]
        tests = independent_evaluations(candidate[:limit])
        if len(tests) == len(piv):
            break
        if limit == len(rhs):
            raise ArithmeticError("The requested pivot variables are dependent")
        available,limit = limit,min(len(rhs),max(limit+32,2*limit))
    inverse, determinant = inverse_square(candidate[tests])
    del candidate
    chart = np.empty((len(piv),len(columns)),dtype=np.int32)
    for start in range(0,limit,batch):
        stop = min(limit,start+batch)
        left,right = np.searchsorted(tests,[start,stop])
        if left < right:
            chart[left:right] = reduced(start,stop)[tests[left:right]-start]
    for start in range(0,len(columns),256):
        stop = min(len(columns),start+256)
        chart[:,start:stop] = matmul_mod(inverse,chart[:,start:stop],PRIME)
    del inverse
    if not np.array_equal(chart[:,piv],np.eye(len(piv),dtype=np.int32)):
        raise ArithmeticError("The native chart is not normalized")
    if any(int(np.flatnonzero(row)[0]) != j for row,j in zip(chart,piv,strict=True)):
        raise ArithmeticError("The requested columns are not the ordered echelon pivots")
    for start in range(0,len(rhs),batch):
        stop = min(len(rhs),start+batch)
        stripe = reduced(start,stop)
        basis = np.ascontiguousarray(stripe[:,piv])
        for j in range(0,len(columns),1024):
            end = min(len(columns),j+1024)
            if not np.array_equal(matmul_mod(basis,chart[:,j:end],PRIME),stripe[:,j:end]):
                raise ArithmeticError("An original equation fails the triangular factorization")
    keep = np.any(chart,axis=0) | (columns == variables)
    return np.ascontiguousarray(chart[:,keep]), columns[keep], tests.tolist(), determinant, checked


def chart(folder, record):
    rows, columns = folder/"rows.npy", folder/"columns.npy"
    if (digest(rows),digest(columns)) != (record["rows_sha256"],record["columns_sha256"]):
        raise ArithmeticError("The independently reconstructed stage differs from the archive")
    return {"rows":np.load(rows,mmap_mode="r",allow_pickle=False),
            "columns":np.load(columns,allow_pickle=False),
            "pivots":np.asarray(record["pivots"],dtype=np.int64)}


def restore(stages, boundary):
    from exact_blas_rows import matmul_mod
    values = boundary.copy()
    for stage in stages:
        values[stage["pivots"]] = 0
    for stage in reversed(stages):
        mat, cols = stage["rows"], stage["columns"]
        values[stage["pivots"]] = (mat[:,-1] - matmul_mod(mat[:,:-1], values[cols[:-1],None], PRIME)[:,0]) % PRIME
    return values


def compare_archive(repository, stages, variables, family):
    from action import npy_digest
    pivot = np.concatenate([s["pivots"] for s in stages])
    free = np.setdiff1d(np.arange(variables,dtype=np.int64),pivot)
    particular = restore(stages,np.zeros(variables,dtype=np.int64)).astype("<u4")
    archive = repository/"data/N4_SU3_j30_solution_receipts_20261118.zip"
    outputs = {"free_variables":free, "particular":particular}
    result = {}
    with ZipFile(archive) as z:
        for key, array in outputs.items():
            stored = np.load(BytesIO(z.read(f"{family}_solve_compact/{key}.npy")),allow_pickle=False)
            if not np.array_equal(array,stored) or npy_digest(array) != npy_digest(stored):
                raise ArithmeticError("The complete solution disagrees with the archived native gauge")
            result[key+"_sha256"] = npy_digest(array)
    return result


def run(repository, inputs, exact, out, count, batch, free_values=None, solution=None, discover_pivots=False):
    if not 1 <= count <= 50 or batch < 1:
        raise ValueError("The coupled system has fifty stages; choose positive strips")
    if (free_values is None) != (solution is None):
        raise ValueError("Supply both a free coefficient array and an output solution path")
    runtime = repository/"algorithms/su3_independent_prime_20261118/runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    from exact_blas_rows import matmul_mod
    out.mkdir(parents=True, exist_ok=True)
    original, source_pin = load_vector(repository/"data/N4_SU3_j30_solution_receipts_20261118.zip",None)
    variables = read(runtime/"su3_correction_profiles_v1.json")["source_dimension"]
    first_size = variables
    stages, results, completed = [], [], {}
    archive = repository/"data/N4_SU3_j30_original_stages_p1000033.zip"
    with ZipFile(archive) as z:
        names = []
        for family,filename in (("first","su3_correction_profiles_v1.json"),("second","su3_second_correction_profiles_v1.json")):
            target_plan = sorted(read(runtime/filename)["targets"],key=lambda t:(t["dimension"],t["index"]))
            planned = [f"{family}/stage{i:02}_target{t['index']:02}.json" for i,t in enumerate(target_plan)]
            if sorted(k for k in z.namelist() if k.startswith(family+"/")) != planned:
                raise ValueError("The native charge plan and archived target order disagree")
            names.extend(planned)
        for name in names[:count]:
            record = json.loads(z.read(name))
            target = record["manifest"]["target"]
            order = 1 if name.startswith("first/") else 2
            if len(stages) == 13:
                variables = first_size + read(runtime/"su3_second_correction_profiles_v1.json")["source_dimension"]
                for previous in stages:
                    previous["columns"][-1] = variables
            if (record["manifest"]["variables"],record["manifest"]["prime"]) != (variables,PRIME):
                raise ArithmeticError("The stage uses different coefficient indices or a different prime")
            folder = (out if order == 1 else out/"second")/Path(name).stem
            folder.mkdir(parents=True,exist_ok=True)
            receipt = folder/"verified.json"
            if not receipt.exists():
                action_dir = inputs/(f"target-{target:02}" if order == 1 else f"second-target-{target:02}")
                A, ids, b, _ = assemble(repository,action_dir,target,exact,order,stream=True)
                for start in range(0,len(b),batch):
                    if not np.array_equal(matmul_mod(A[start:start+batch],original[ids,None],PRIME)[:,0],
                                          b[start:start+batch]):
                        raise ArithmeticError("The archived solution fails this original target")
                if discover_pivots:
                    from stream_elimination import discover
                    rows, cols, tests, det, checked = discover(A,ids,b,stages,variables,batch)
                    found = [int(cols[np.flatnonzero(row)[0]]) for row in rows]
                    if found != record["pivots"]:
                        raise ArithmeticError("Discovered pivots and the archived native gauge disagree")
                else:
                    rows, cols, tests, det, checked = recover(A,ids,b,stages,record,variables,batch)
                save_array(folder/"rows.npy",rows)
                save_array(folder/"columns.npy",cols)
                del rows, cols
                stage = chart(folder,record)
                report = {"target":target,"rank_increment":record["rank"],"incident_variables":len(ids),
                          "method":"discovered" if discover_pivots else "archive-gauge",
                          "evaluations":len(b),"selected_evaluations":tests,"minor":det,
                          "verified_entries":int(checked),"chart_shape":list(stage["rows"].shape),
                          "rows_sha256":record["rows_sha256"],"columns_sha256":record["columns_sha256"]}
                write(receipt,report)
                del A
            else:
                stage = chart(folder,record)
                report = read(receipt)
                if discover_pivots and report.get("method") != "discovered":
                    raise ValueError("Use a separate output directory for independent pivot discovery")
                if (report["target"],report["rank_increment"],report["rows_sha256"],report["columns_sha256"]) != (
                        target,len(stage["pivots"]),record["rows_sha256"],record["columns_sha256"]):
                    raise ValueError("Stage receipt and archived gauge differ")
            stages.append(stage)
            results.append({"order":order,**report})
            print("verified stage",len(stages),target,record["rank"],flush=True)
            if len(stages) in (13,50):
                family = "first" if len(stages) == 13 else "second"
                completed[family] = compare_archive(repository,stages,variables,family)
    piv = np.concatenate([s["pivots"] for s in stages])
    if len(set(map(int,piv))) != len(piv):
        raise ArithmeticError("A pivot was constrained twice")
    boundary = original[:variables].astype(np.int64)
    boundary[piv] = 0
    if not np.array_equal(restore(stages,boundary),original[:variables]):
        raise ArithmeticError("The triangular solve failed to restore masked production coefficients")
    free = np.setdiff1d(np.arange(variables),piv)
    if free_values is not None:
        supplied = np.load(free_values,allow_pickle=False)
        if supplied.shape != (len(free),) or supplied.dtype.kind not in "iu" or np.any(supplied < 0) or np.any(supplied >= PRIME):
            raise ValueError("Provide one residue per free variable in increasing native index order")
        boundary = np.zeros(variables,dtype=np.int64)
        boundary[free] = supplied
        save_array(solution,restore(stages,boundary).astype("<u4"))
    determinant = 1
    for report in results:
        determinant = determinant * report["minor"] % PRIME
    answer = {"prime":PRIME,"variables":variables,"rank":len(piv),"free_variables":len(free),
              "ordered_native_minor":determinant, "archived_solutions":completed,
              "masked_original_pivots_verified":len(piv),"production_vector_sha256":source_pin,
              "archive_sha256":digest(archive),"verified_entries":sum(r["verified_entries"] for r in results),
              "stages":results}
    write(out/f"prefix-{count:02}.json",answer)
    return answer


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","inputs","exact","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--count",type=int,default=50)
    p.add_argument("--batch",type=int,default=128)
    p.add_argument("--free-values",type=Path)
    p.add_argument("--solution",type=Path)
    p.add_argument("--discover",action="store_true",help="Find every pivot and rank from the action before comparison")
    a = p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/".stages.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        result = run(a.repository.resolve(),a.inputs,a.exact,a.out,a.count,a.batch,a.free_values,a.solution,a.discover)
    print(json.dumps({k:v for k,v in result.items() if k != "stages"},indent=2))
