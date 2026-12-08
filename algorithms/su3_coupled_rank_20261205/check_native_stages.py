"""Check native stage digests and substitute full affine and homogeneous vectors by source rows."""
import argparse
from hashlib import file_digest, sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from action import PRIME, npy_digest
from check_projection import indices
from contracted import load_vector
from shared_targets import read, write


def source_rows(native, exact, order, target, kind, source, count, width, checksum):
    subdir = f"source-{source:02}" if order == 1 else f"{kind}-{source:02}"
    base = native/(f"target-{target:02}" if order == 1 else f"second-target-{target:02}")
    header = BytesIO()
    np.lib.format.write_array_header_1_0(header,{"descr":"<u4","fortran_order":False,"shape":(count,width)})
    digest = sha256(header.getvalue())
    used = 0
    if (base/"result.json").is_file():
        paths = sorted((base/subdir).glob("*.npy"))
    else:
        paths = sorted((exact/f"e{order}_t{target:02}_{kind}_{source:02}").glob("[0-9]*.json.gz"))
    for path in paths:
        if path.suffix == ".npy":
            start, stop = map(int,path.stem.split("-"))
            values = np.load(path,allow_pickle=False)
        else:
            record = read(path)
            start,stop = record["inputs"]["first"],record["inputs"]["stop"]
            values = np.asarray([[x % PRIME * pow(d,-1,PRIME) % PRIME for x in row]
                                 for d,row in record["rows"]],dtype="<u4")
        if start != used or values.dtype != np.dtype("<u4") or values.shape != (stop-start,width):
            raise ValueError("Invalid row ordering, dimensions or native residue type")
        digest.update(values.tobytes())
        yield start,values
        used = stop
    if used != count or digest.hexdigest() != checksum:
        raise ArithmeticError("An original uneliminated coupling differs from the published action")


def verify(repository, native, exact, recovered, discovered, count):
    if not 1 <= count <= 50:
        raise ValueError("Select one to fifty native stages")
    base = repository/"algorithms/su3_independent_prime_20261118"
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    records = {(r["equation"],r["target"]):r for r in ref["targets"]}
    offsets = {name:indices(base,2,name) for name in ("first","second_Q0","second_Q1")}
    stages = []
    variables = 28311 if count <= 13 else 77639
    with ZipFile(repository/"data/N4_SU3_j30_original_stages_p1000033.zip") as archive:
        names = sorted(n for n in archive.namelist() if n.startswith(("first/","second/")))
        for name in names[:count]:
            record = json.loads(archive.read(name))
            order = 1 if name.startswith("first/") else 2
            relative = Path(Path(name).stem) if order == 1 else Path(name).with_suffix("")
            left, right = recovered/relative, discovered/relative
            for directory,method in ((left,"archive-gauge"),(right,"discovered")):
                status = read(directory/"verified.json")
                if status.get("method") != method and not (method == "archive-gauge" and "method" not in status):
                    raise ValueError("Two independent elimination methods are required")
                for key in ("rows","columns"):
                    path = directory/(key+".npy")
                    with path.open("rb") as f:
                        if file_digest(f,"sha256").hexdigest() != record[key+"_sha256"]:
                            raise ArithmeticError("Elimination and the original native digest disagree")
            rows = np.load(right/"rows.npy",mmap_mode="r",allow_pickle=False)
            cols = np.load(right/"columns.npy",allow_pickle=False)
            pivots = np.asarray(record["pivots"],dtype=np.int64)
            if len(rows) != len(pivots) or rows.shape[1] != len(cols) or cols[-1] != record["manifest"]["variables"]:
                raise ArithmeticError("Invalid augmented coordinate convention")
            stages.append((order,record["manifest"]["target"],rows,cols[:-1],pivots))
    pivot = np.concatenate([s[-1] for s in stages])
    free = np.setdiff1d(np.arange(variables),pivot)
    if len(pivot)+len(free) != variables or variables*(PRIME-1)**2 >= 2**63:
        raise ArithmeticError("Repeated pivots or insufficient signed accumulator")
    # Column 0 is the zero-free particular. Columns 1 and 2 solve the
    # homogeneous system on different dense, prescribed free assignments.
    vectors = np.zeros((variables,3),dtype=np.int64)
    vectors[free,1] = (free+1) % PRIME
    vectors[free,2] = ((free+3)*(free+7)) % PRIME
    for _,_,rows,cols,pivots in reversed(stages):
        for start in range(0,len(pivots),64):
            chosen = slice(start,start+64)
            coeff = rows[chosen,:-1].astype(np.int64)
            block = -(coeff @ vectors[cols])
            block[:,0] += rows[chosen,-1]
            vectors[pivots[chosen]] = block % PRIME
    family = {13:"first",50:"second"}.get(count)
    archive_path = repository/"data/N4_SU3_j30_solution_receipts_20261118.zip"
    if family:
        with ZipFile(archive_path) as z:
            for key, value in (("free_variables",free),("particular",vectors[:,0])):
                prior = np.load(BytesIO(z.read(f"{family}_solve_compact/{key}.npy")),allow_pickle=False)
                if not np.array_equal(value,prior):
                    raise ArithmeticError("Complete free coordinates or particular solution differ")
    original,_ = load_vector(archive_path,None)
    vectors = np.column_stack((vectors,original[:variables])).astype(np.int64)
    total_matrices = total_entries = 0
    receipts = []
    for order,t,_,_,_ in stages:
        meta = records[order,t]
        width = meta["coordinates"]
        image = np.zeros((width,4),dtype=np.int64)
        for kind,s,target,n,k,digest in meta["matrices"]:
            if (k,target) != (width,t):
                raise ValueError("Mismatched target")
            for j,block in source_rows(native,exact,order,t,kind,s,n,width,digest):
                i = offsets[kind][s]+j
                image = (image+block.astype(np.int64).T @ vectors[i:i+len(block)]) % PRIME
            total_matrices += 1
            total_entries += n*width
        rhs = image[:,0].astype("<u4")
        if np.any(image[:,1:3]) or not np.array_equal(rhs,image[:,3]) or npy_digest(rhs) != meta["rhs_sha256"]:
            raise ArithmeticError("A direct affine or homogeneous original residual is nonzero")
        receipts.append({"order":order,"target":t,"coordinates":width,"matrices":len(meta["matrices"])})
    return {"prime":PRIME,"stages":count,"variables":variables,"rank":len(pivot),"free":len(free),
            "matching_archived_stage_payloads":2*count,"original_matrices":total_matrices,
            "original_matrix_entries":total_entries,"zero_solution_residuals":4*sum(r["coordinates"] for r in receipts),
            "particular_sha256":npy_digest(vectors[:,0].astype("<u4")),
            "free_indices_sha256":npy_digest(free.astype("<i8")),"targets":receipts}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("repository","native","exact","recovered","discovered","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--count",type=int,required=True)
    a = p.parse_args()
    result = verify(a.repository,a.native,a.exact,a.recovered,a.discovered,a.count)
    write(a.out,result)
    print(json.dumps({k:v for k,v in result.items() if k != "targets"},indent=2))
