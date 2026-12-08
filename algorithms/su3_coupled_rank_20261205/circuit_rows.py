"""Reconstruct selected original second-correction matrices and verify their published byte digests."""
import argparse
import fcntl
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
import os
from pathlib import Path
import pickle
import time

import numpy as np

from contracted import PRIME, setup
from eliminate import atomic
from shared_targets import read, write
from trace_circuit import FrameEvaluator


def checked_link(path, dest):
    try:
        os.link(path,dest)
    except FileExistsError:
        if path.read_bytes() != dest.read_bytes():
            raise ArithmeticError(f"Conflicting native chunk {dest}")


def run(repository, folder, library, target, tasks, link_to):
    package = repository/"algorithms/su3_independent_prime_20261118"
    runtime = package/"runtime/work/sp3-native.nosync"
    manifest = read(package/"SOURCE_MANIFEST.json")
    plans, _, algebra, quantum, profile = setup(package)
    from g2_full_classical_screen_v1 import sector
    from su3_second_correction_map_v1 import target_frame

    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    matches = [r for r in ref["targets"] if r["equation"]==2 and r["target"]==target]
    if len(matches)!=1:
        raise ValueError("Unknown or ambiguous second-correction target")
    controls = {(k,i):(n,width,digest) for k,i,t,n,width,digest in matches[0]["matrices"] if t==target}
    if not tasks:
        tasks = list(controls)
    if any(pair not in controls for pair in tasks) or len(set(tasks))!=len(tasks):
        raise ValueError("Supply distinct incident source matrices")
    pins = {}
    names = ("su3_second_correction_profiles_v1.json","su3_second_quantum_profiles_v1.json",
             "su_quantum_integer_v1.py","su_quantum_integer_v1.cpp","su_trace_adapter_v1.py",
             "native_su_projection_v1.py","su_full_projection_native_v1.cpp",
             "su_trace_canonical_v1.hpp","su3_second_correction_map_v1.py")
    for name in names:
        path = runtime/name
        pins[name]=sha256(path.read_bytes()).hexdigest()
        if pins[name]!=manifest[path.relative_to(package).as_posix()]:
            raise ValueError(f"Unexpected native input {name}")
    for name in ("trace_circuit.cpp","trace_circuit.py","circuit_rows.py"):
        pins[name]=sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
    pins["compiled_circuit"]=sha256(library.read_bytes()).hexdigest()

    plan=plans[1]
    target_data=plan["targets"][target]
    shape=tuple((tuple(k),n) for k,n in target_data["profile"])
    weights=sector(tuple(plan["mu"]),plan["target_length"])
    frame, _ = target_frame(plan,target)
    evaluator = FrameEvaluator(frame,library)
    derivatives=sum(plan["mu"][:2])

    @lru_cache(32768)
    def word_shape(word):
        return profile(tuple(l for tr in word for l in tr))

    for kind,i in tasks:
        second = kind=="second_Q0"
        source = (package/"second_basis/shard0"/f"sources{i:02}" if second
                  else package/"first_basis"/f"profile{i:02}")/"independent_seeds.pkl"
        raw=source.read_bytes()
        pin=sha256(raw).hexdigest()
        n,width,digest=controls[kind,i]
        if pin!=manifest[source.relative_to(package).as_posix()] or width!=frame.ncols:
            raise ValueError("The source basis or evaluation frame changed")
        seeds=pickle.loads(raw)
        if len(seeds)!=n:
            raise ArithmeticError("Incomplete source basis")
        relative=Path(f"second-target-{target:02}")/f"{kind}-{i:02}"
        dest=folder/relative
        dest.mkdir(parents=True,exist_ok=True)
        with (dest/"circuit.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            contract={"target":target,"kind":kind,"source":i,"prime":PRIME,"source_sha256":pin,
                      "shape":[n,width],"expected_npy_sha256":digest,"inputs":pins}
            if (dest/"contract.json").exists() and read(dest/"contract.json")!=contract:
                raise ValueError("Incompatible circuit checkpoint")
            write(dest/"contract.json",contract)
            header=BytesIO()
            np.lib.format.write_array_header_1_0(header,{"descr":"<u4","fortran_order":False,"shape":(n,width)})
            actual=sha256(header.getvalue())
            paths=[]
            for begin in range(0,n,32):
                end=min(begin+32,n)
                path=dest/f"{begin:05}-{end:05}.npy"
                log=path.with_suffix(".json")
                if not (path.exists() and log.exists()):
                    started=time.perf_counter_ns()
                    cpu=time.process_time_ns()
                    matrix=np.empty((end-begin,width),dtype="<u4")
                    counts=np.zeros(4,dtype=np.int64)
                    for j in range(begin,end):
                        expr=algebra.parity_project({seeds[j]:1},-1)
                        image=algebra.differential(expr) if second else quantum.act(expr,1,3)
                        selected={w:int(c.numerator)*pow(int(c.denominator),-1,PRIME)%PRIME
                                  for w,c in image.items() if word_shape(w)==shape}
                        matrix[j-begin],statistics=evaluator.project(selected,weights,derivatives)
                        counts[:3]+=statistics[:3]
                        counts[3]=max(counts[3],statistics[3])
                    buf=BytesIO()
                    np.save(buf,matrix,allow_pickle=False)
                    atomic(path,buf.getvalue())
                    write(log,{"npy_sha256":sha256(buf.getvalue()).hexdigest(),
                               "cpu_ns":time.process_time_ns()-cpu,"wall_ns":time.perf_counter_ns()-started,
                               "programs":int(counts[0]),"suffix_states":int(counts[1]),
                               "matrix_or_trace_products":int(counts[2]),"peak_numeric_buffer_bytes":int(counts[3])})
                raw=path.read_bytes()
                if sha256(raw).hexdigest()!=read(log)["npy_sha256"]:
                    raise ArithmeticError("A stored evaluation chunk changed")
                matrix=np.load(BytesIO(raw),allow_pickle=False)
                if matrix.dtype!=np.dtype("<u4") or matrix.shape!=(end-begin,width) or np.any(matrix>=PRIME):
                    raise ArithmeticError("Invalid row checkpoint")
                actual.update(matrix.tobytes())
                paths.append(path)
                if begin%256==0 or end==n:
                    print(target,kind,i,end,n,flush=True)
            if actual.hexdigest()!=digest:
                raise ArithmeticError("The reconstructed matrix differs from the pinned original")
            if link_to is not None:
                output=link_to/relative
                output.mkdir(parents=True,exist_ok=True)
                for path in paths:
                    checked_link(path,output/path.name)
            receipts=[read(p.with_suffix(".json")) for p in paths]
            write(dest/"verified.json",{**contract,"observed_npy_sha256":actual.hexdigest(),
                  "verified_entries":n*width,"chunks":len(paths),
                  "chunk_cpu_ns":sum(r["cpu_ns"] for r in receipts),
                  "peak_numeric_buffer_bytes":max(r["peak_numeric_buffer_bytes"] for r in receipts)})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",required=True,type=Path)
    parser.add_argument("--folder",required=True,type=Path)
    parser.add_argument("--library",required=True,type=Path)
    parser.add_argument("--target",required=True,type=int)
    parser.add_argument("--matrix",action="append",nargs=2,default=[],metavar=("KIND","INDEX"),
                        help="Reconstruct a selected matrix. The default covers the complete target.")
    parser.add_argument("--link-to",type=Path,help="Make verified chunks available to the original stage solver")
    a=parser.parse_args()
    run(a.repository.resolve(),a.folder.resolve(),a.library.resolve(),a.target,
        [(kind,int(i)) for kind,i in a.matrix],a.link_to.resolve() if a.link_to else None)
