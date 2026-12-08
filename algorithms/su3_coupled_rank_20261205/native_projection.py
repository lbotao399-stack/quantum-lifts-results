"""Solve one complete nonzero first-equation target and independently replay every free direction."""
import argparse
from hashlib import file_digest, sha256
from io import BytesIO
import json
from pathlib import Path
import sys

import numpy as np

from action import PRIME, npy_digest
from contracted import load_vector
from eliminate import atomic, chunks, inventory as rational_inventory
from shared_targets import read, write


class EvaluationStrips:
    """Read consecutive native evaluations from the original variable-row batches."""

    def __init__(self, width, count):
        self.shape = (width,count)
        self.blocks = []

    def __getitem__(self, evaluations):
        start, stop, step = evaluations.indices(self.shape[0])
        if step != 1:
            raise ValueError("Expected consecutive evaluation indices")
        result = np.empty((stop-start,self.shape[1]),dtype=np.int32)
        for offset, rows in self.blocks:
            result[:,offset:offset+len(rows)] = rows[:,start:stop].T
        return result


def assemble(repository, folder, target, exact=None, order=1, stream=False):
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    expected = next(v for v in ref["targets"] if (v["equation"],v["target"]) == (order,target))
    width = expected["coordinates"]
    package = repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    first = read(runtime/"su3_correction_profiles_v1.json")
    first_offsets = np.cumsum([0]+[s["dimension"] for s in first["sources"]])
    offsets = {"first":first_offsets, "second_Q1":first_offsets}
    if order == 2:
        second = read(runtime/"su3_second_correction_profiles_v1.json")
        offsets["second_Q0"] = first_offsets[-1] + np.cumsum([0]+[s["dimension"] for s in second["sources"]])
    total = sum(n for _,_,_,n,_,_ in expected["matrices"])
    A = EvaluationStrips(width,total) if stream else np.empty((width,total), dtype=np.int32)

    def add(offset, rows):
        if stream:
            A.blocks.append((offset,rows))
        else:
            A[:,offset:offset+len(rows)] = rows.T

    ids = []
    inventory, lifted = {}, {}
    if (folder/"result.json").exists():
        src = read(folder/"result.json")
        if (src["order"],src["target"],src["prime"],src["coordinates"]) != (order,target,PRIME,width):
            raise ValueError("A different evaluation frame was supplied")
        inventory = {(r.get("kind","first"),r["source"]):r for r in src["matrices"]}
        if len(inventory) != len(expected["matrices"]):
            raise ValueError("The native action inventory is incomplete")
    elif exact is not None:
        lifted = {(v[0],v[1]):v for v in rational_inventory(package,exact,expected,order,target,False)}
    else:
        raise FileNotFoundError(folder/"result.json")
    for kind,i,t,n,k,checksum in expected["matrices"]:
        begin = len(ids)
        off = offsets[kind]
        ids.extend(range(int(off[i]), int(off[i+1])))
        if (t,k,n) != (target,width,off[i+1]-off[i]):
            raise ArithmeticError("A native matrix has the wrong incidence")
        if lifted:
            for offset, _, rows in chunks(lifted[kind,i]):
                start = int(offset-off[i])+begin
                add(start,rows)
            continue
        record = inventory[kind,i]
        if (n,record["offset"],checksum,width) != (record["rows"],off[i],record["npy_sha256"],record["width"]):
            raise ArithmeticError("A full native matrix is missing")
        buf = BytesIO()
        np.lib.format.write_array_header_1_0(buf, {"descr":"<u4","fortran_order":False,"shape":(n,width)})
        digest = sha256(buf.getvalue())
        directory = folder / (f"source-{i:02}" if order == 1 else f"{kind}-{i:02}")
        for start in range(0,n,32):
            stop = min(n,start+32)
            rows = np.load(directory/f"{start:05}-{stop:05}.npy",mmap_mode="r" if stream else None,allow_pickle=False)
            if rows.dtype != np.dtype("<u4") or rows.shape != (stop-start,width) or np.any(rows >= PRIME):
                raise ValueError("Invalid production row batch")
            digest.update(rows.tobytes())
            add(begin+start,rows)
        if digest.hexdigest() != checksum:
            raise ArithmeticError("Native action digest mismatch")
    if len(set(ids)) != A.shape[1]:
        raise ArithmeticError("A correction variable was repeated")
    rhsfile = Path(__file__).with_name("data")/"native-rhs"/f"{order}-{target}.json.gz"
    if rhsfile.exists():
        raw = read(rhsfile)
        rhs = np.asarray([int(x) % PRIME * pow(raw["denominator"],-1,PRIME) % PRIME for x in raw["numerators"]],
                         dtype="<u4")
    else:
        rhs = np.zeros(width,dtype="<u4")
    if npy_digest(rhs) != expected["rhs_sha256"]:
        raise ArithmeticError("Native right-hand side digest mismatch")
    return A, np.asarray(ids,dtype=np.int64), rhs, runtime


def save_array(path, array):
    f = BytesIO()
    np.save(f,array,allow_pickle=False)
    atomic(path,f.getvalue())


def solve(repository, folder, target, out, review_only=False):
    from flint import nmod_mat
    A, ids, b, runtime = assemble(repository,folder,target)
    sys.path.insert(0,str(runtime))
    import sp_environment
    from bounded_flint_rref import rref
    from exact_blas_rows import matmul_mod
    out.mkdir(parents=True,exist_ok=True)
    if not review_only:
        rows, rank = rref(np.column_stack((A,b.astype(np.int32))), PRIME)
        piv = np.asarray([int(np.flatnonzero(row)[0]) for row in rows],dtype=np.int64)
        if len(piv) != rank or np.any(piv >= len(ids)):
            raise ArithmeticError("The projected affine system is inconsistent")
        save_array(out/"rows.npy",rows)
        write(out/"pivots.json",piv.tolist())
    M = np.load(out/"rows.npy",mmap_mode="r",allow_pickle=False)
    piv = np.asarray(read(out/"pivots.json"),dtype=np.int64)
    rank = len(piv)
    if (M.shape != (rank,len(ids)+1) or any(np.diff(piv) <= 0) or np.any(piv < 0) or np.any(piv >= len(ids))
            or not np.array_equal(M[:,piv],np.eye(rank,dtype=np.int32))):
        raise ArithmeticError("The reduced chart is not normalized on its pivots")
    basis = A[:,piv]
    free = np.setdiff1d(np.arange(len(ids)),piv)
    # Each free column and the inhomogeneous coordinate are checked against
    # original evaluations, independently of all steps of row reduction.
    for begin in range(0,len(free),64):
        chosen = free[begin:begin+64]
        if not np.array_equal(matmul_mod(basis,M[:,chosen],PRIME),A[:,chosen]):
            raise ArithmeticError("A homogeneous direction failed on an original evaluation")
    if not np.array_equal(matmul_mod(basis,M[:,-1:],PRIME)[:,0],b):
        raise ArithmeticError("The native particular has a nonzero residual")
    del basis
    # Independent lower bound from a square taken directly from the unreduced rows.
    reduced, bound = rref(np.ascontiguousarray(A[:,piv].T), PRIME)
    if bound != rank:
        raise ArithmeticError("The claimed pivot variables are dependent")
    coords = [int(np.flatnonzero(row)[0]) for row in reduced]
    del reduced
    minor = nmod_mat(A[np.ix_(coords,piv)].tolist(),PRIME)
    determinant = int(minor.det())
    if not determinant:
        raise ArithmeticError("The independently selected original minor is singular")
    original, pin = load_vector(repository/"data/N4_SU3_j30_solution_receipts_20261118.zip",None)
    restored = (M[:,-1].astype(np.int64) - matmul_mod(M[:,free],original[ids[free],None],PRIME)[:,0]) % PRIME
    if not np.array_equal(restored, original[ids[piv]]):
        raise ArithmeticError("Masked coefficients of the full production solution differ")
    particular = M[:,-1].astype("<u4")
    write(out/"particular.json",{"native_pivots":ids[piv].tolist(),"native_evaluations":coords,
          "particular_on_pivots":particular.tolist(),"prime":PRIME})
    with (out/"rows.npy").open("rb") as f:
        matrix_digest = file_digest(f,"sha256").hexdigest()
    result = {"order":1,"target":target,"prime":PRIME,"target_dimension":read(folder/"result.json")["dimension"],
              "incident_variables":len(ids),"rank":rank,"free_incident_variables":len(free),
              "evaluation_coordinates":len(b),"original_minor_determinant":determinant,
              "homogeneous_zero_residuals":len(b)*len(free),"particular_zero_residuals":len(b),
              "nonzero_particular_pivots":int(np.count_nonzero(particular)),
              "nonzero_rhs_coordinates":int(np.count_nonzero(b)),"masked_original_pivots_checked":rank,
              "original_vector_sha256":pin,"rref_npy_sha256":matrix_digest,
              "particular_file_sha256":sha256((out/"particular.json").read_bytes()).hexdigest()}
    write(out/"result.json",result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","folder","out"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--target",type=int,required=True)
    p.add_argument("--review-only",action="store_true")
    a=p.parse_args()
    print(json.dumps(solve(a.repository.resolve(),a.folder,a.target,a.out,a.review_only),indent=2))
