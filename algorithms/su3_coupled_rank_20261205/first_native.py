"""Stream the incident correction rows on a production target at its original prime."""
import argparse
import fcntl
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import pickle
import sys

import numpy as np

from action import PRIME
from eliminate import atomic
from shared_targets import read, write


def run(repository, destination, targets, workers, row_batch, order=1):
    package = repository / "algorithms/su3_independent_prime_20261118"
    runtime = package / "runtime/work/sp3-native.nosync"
    sys.path.insert(0, str(runtime))
    import sp_environment
    import su_trace_adapter_v1 as algebra
    from g2_full_classical_screen_v1 import sector
    from native_su_parallel_v1 import evaluate, evaluate_profile
    from native_su_projection_v1 import project
    from su3_correction_map_v2 import target_frame as first_frame
    from su3_second_correction_map_v1 import target_frame as second_frame
    from sp_full_profiles import profile
    from su_quantum_integer_v1 import act

    manifest = read(package / "SOURCE_MANIFEST.json")
    first_path = runtime / "su3_correction_profiles_v1.json"
    second_path = runtime / "su3_second_correction_profiles_v1.json"
    quantum_path = runtime / "su3_second_quantum_profiles_v1.json"
    plan_paths = [first_path] if order == 1 else [first_path,second_path,quantum_path]
    for path in plan_paths:
        if sha256(path.read_bytes()).hexdigest() != manifest[path.relative_to(package).as_posix()]:
            raise ValueError("The production profile plan changed")
    first = read(first_path)
    first_size = first["source_dimension"]
    if order == 1:
        plan = first
        families = [("first",first,0)]
    else:
        plan = read(second_path)
        families = [("second_Q0",plan,first_size),("second_Q1",read(quantum_path),0)]
    ref = read(repository / "data/N4_SU3_j30_independent_residuals_20261118.json")
    controls = {t["target"]:t for t in ref["targets"] if t["equation"] == order}
    if len(set(targets)) != len(targets) or any(t not in controls for t in targets):
        raise ValueError("Supply distinct original target indices")
    inputs = {f.name:sha256(f.read_bytes()).hexdigest() for f in (
        runtime/"native_su_parallel_v1.py", runtime/"native_su_projection_v1.py",
        runtime/"native_su_profile_derivation_v1.py", runtime/"native_su_derivation_v1.py",
        runtime/"su_full_projection_native_v1.cpp")}
    if order == 2:
        for name in ("su_quantum_integer_v1.py","su3_second_correction_map_v1.py","native_su_values_v1.py"):
            inputs[name] = sha256((runtime/name).read_bytes()).hexdigest()
    if any(manifest[(runtime/name).relative_to(package).as_posix()] != v for name,v in inputs.items()):
        raise ValueError("A production kernel changed")

    @lru_cache(65536)
    def word_profile(word):
        return profile(tuple(letter for trace in word for letter in trace))

    def source_blocks(target):
        for kind, family, initial in families:
            offset = initial
            for source in family["sources"]:
                if target in source["targets"]:
                    yield kind, source, offset
                offset += source["dimension"]

    for t in targets:
        target = plan["targets"][t]
        frame, _ = first_frame(target) if order == 1 else second_frame(plan,t)
        shape = tuple((tuple(k),n) for k,n in target["profile"])
        target_sector = sector(tuple(plan["mu"]), 10 if order == 1 else 9)
        dest = destination / (f"target-{t:02}" if order == 1 else f"second-target-{t:02}")
        result = []
        expected = {(k,i):(n,width,digest) for k,i,j,n,width,digest in controls[t]["matrices"] if j == t}
        for kind, source, base in source_blocks(t):
            i, n = source["index"], source["dimension"]
            seed_folder = (package / "second_basis/shard0" / f"sources{i:02}" if kind == "second_Q0"
                           else package / "first_basis" / f"profile{i:02}")
            seeds_path = seed_folder / "independent_seeds.pkl"
            raw = seeds_path.read_bytes()
            pin = sha256(raw).hexdigest()
            control = expected[kind,i]
            if pin != manifest[seeds_path.relative_to(package).as_posix()] or control[:2] != (n,frame.ncols):
                raise ArithmeticError("Native recipe or incidence differs from the original")
            seeds = pickle.loads(raw)
            if len(seeds) != n:
                raise ValueError("Incomplete seed list")
            folder = dest / (f"source-{i:02}" if order == 1 else f"{kind}-{i:02}")
            folder.mkdir(parents=True, exist_ok=True)
            contract = {"target":t,"source":i,"native_offset":base,"source_sha256":pin,
                        "expected_native_npy":control[2],"rows":n,"width":frame.ncols,
                        "prime":PRIME,"chunk_rows":32,"kernels":inputs}
            if order == 2:
                contract["kind"] = kind
            if (folder/"inputs.json").exists() and read(folder/"inputs.json") != contract:
                raise ValueError("Incompatible native checkpoint")
            write(folder/"inputs.json",contract)
            header = BytesIO()
            np.lib.format.write_array_header_1_0(header, {"descr":"<u4","fortran_order":False,"shape":(n,frame.ncols)})
            digest = sha256(header.getvalue())
            for begin in range(0,n,32):
                end = min(n, begin+32)
                path = folder / f"{begin:05}-{end:05}.npy"
                if not path.exists():
                    rows = np.empty((end-begin,frame.ncols), dtype="<u4")
                    for start in range(begin,end,row_batch):
                        stop = min(start+row_batch,end)
                        words = [algebra.parity_project({s:1}, -1) for s in seeds[start:stop]]
                        if kind == "second_Q1":
                            expressions = []
                            for word in words:
                                image = {}
                                for w,c in act(word,1,3).items():
                                    if word_profile(w) == shape:
                                        c = Fraction(c)
                                        image[w] = c.numerator * pow(c.denominator,-1,PRIME) % PRIME
                                expressions.append(project(image,target_sector,PRIME))
                            values = evaluate(expressions,frame,workers)
                        else:
                            source_sector = sector(tuple(plan["mu"]),9 if order == 1 else 8)
                            expressions = [project(word,source_sector,PRIME) for word in words]
                            values = evaluate_profile(expressions,frame,source["profile"],target["profile"],workers)
                        rows[start-begin:stop-begin] = values
                    buf = BytesIO()
                    np.save(buf,rows,allow_pickle=False)
                    atomic(path,buf.getvalue())
                else:
                    rows = np.load(path,allow_pickle=False)
                if rows.shape != (end-begin,frame.ncols) or rows.dtype != np.dtype("<u4") or np.any(rows >= PRIME):
                    raise ValueError("Invalid native checkpoint rows")
                digest.update(rows.tobytes())
                if begin % 256 == 0:
                    print(t,i,end,n,flush=True)
            if digest.hexdigest() != control[2]:
                raise ArithmeticError("The reconstructed full block differs from production")
            record = {"source":i,"offset":base,"rows":n,"width":frame.ncols,"npy_sha256":digest.hexdigest()}
            if order == 2:
                record["kind"] = kind
            result.append(record)
        if len(result) != len(controls[t]["matrices"]) or {(v.get("kind","first"),v["source"]) for v in result} != expected.keys():
            raise ArithmeticError("Not all native couplings were constructed")
        write(dest / "result.json", {"order":order,"target":t,"prime":PRIME,
              "dimension":target["dimension"],"coordinates":frame.ncols,"matrices":result})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--folder", type=Path, required=True)
    p.add_argument("--targets", type=int, nargs="+", required=True)
    p.add_argument("--order", type=int, choices=(1,2), default=1)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--row-batch", type=int, default=8)
    a = p.parse_args()
    if a.workers < 1 or a.row_batch < 1 or len(set(a.targets)) != len(a.targets):
        p.error("Supply positive batch and thread counts and distinct target indices")
    a.folder.mkdir(parents=True,exist_ok=True)
    for target in a.targets:
        with (a.folder/f".order{a.order}-target{target:02}.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            run(a.repository.resolve(),a.folder,[target],a.workers,a.row_batch,a.order)
