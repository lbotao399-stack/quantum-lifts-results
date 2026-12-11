#!/usr/bin/env python3
"""Run the frozen reference calibration, only after an immutable registration."""
from __future__ import annotations

import os
for name in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
    os.environ[name] = "1"
if hasattr(os, "sched_getaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import signal
import subprocess
import sys
import time

import numpy as np
import scipy
import scipy.linalg

from numeric_certificate import certify, ratio_interval, add_up, mul_up, up, common_commutant_certificate

RUN_STARTED = False


class Stream:
    def __init__(self, seed):
        self.seed = bytes.fromhex(seed)
        self.counter = 0
        self.buffer = b""

    def integer(self, bits):
        if not self.buffer:
            self.buffer = hashlib.sha256(self.seed + self.counter.to_bytes(8, "big")).digest()
            self.counter += 1
        word, self.buffer = self.buffer[:8], self.buffer[8:]
        return int.from_bytes(word, "big") & ((1 << bits) - 1)


def generate(kind, seed, n):
    stream = Stream(seed)
    if kind == "wigner":
        integers = np.zeros((n, n), dtype=np.int64)
        for i in range(n):
            for j in range(i, n):
                integers[i, j] = integers[j, i] = stream.integer(21) - (1 << 20)
        integers += np.eye(n, dtype=np.int64) * ((n+1) << 20)
        matrix = integers.astype(np.float64) * 2.0**-20
        extra = {"grid_power":20,"positive_shift":n+1}
    else:
        draws, duplicates = set(), 0
        while len(draws) < n:
            v = stream.integer(40)
            if v in draws:
                duplicates += 1
            draws.add(v)
        level_integers = sorted(draws)
        levels = np.array(level_integers, dtype=np.float64) * 2.0**-40 + 1
        q = np.eye(n)
        signs = []
        for _ in range(4):
            v = np.array([2*stream.integer(1)-1 for _ in range(n)],dtype=np.float64)
            signs.append([int(x) for x in v])
            h = np.eye(n) - np.outer(v, v)*(2/n)
            q = h @ q
        raw = (q * levels) @ q.T
        integers = np.zeros((n,n),dtype=np.int64)
        for i in range(n):
            for j in range(i,n):
                integers[i,j] = integers[j,i] = int(np.rint(raw[i,j]*2.0**40))
        matrix = integers.astype(np.float64)*2.0**-40
        qmax=float(np.max(np.abs(q)))
        # Q is an exact product of four dyadic orthogonal factors. Only the
        # subsequent product with levels and final input-grid rounding matter.
        floating_entry_error=mul_up(4*(n+3)*2.0**-53,
            add_up(mul_up(mul_up(n,mul_up(qmax,qmax)),float(max(levels))),1))
        grid_error=mul_up(n,add_up(floating_entry_error,2.0**-41))
        extra={"grid_power":40,"original_level_integers":level_integers,
               "duplicate_level_redraws":duplicates,"householder_signs":signs,
               "ideal_level_displacement_bound":grid_error}
    digest=hashlib.sha256(integers.astype("<i8").tobytes()).hexdigest()
    return matrix,digest,extra


def registered_files(root, here, registration):
    plan=json.loads((here/"PLAN.json").read_text())
    hashes={}
    for name in plan["registration_files"]:
        relative=(here/name).relative_to(root).as_posix()
        registered=subprocess.check_output(["git","show",registration+":"+relative],cwd=root)
        actual=(here/name).read_bytes()
        assert registered == actual, "File differs from immutable registration: "+relative
        hashes[name]=hashlib.sha256(actual).hexdigest()
    return plan,hashes


def extra_checks(matrix, values, vectors):
    n=matrix.shape[0]
    b=np.eye(n)
    for i in range(0,n,2):
        b[i,i+1]=1
    inverse=2*np.eye(n)-b
    metric=b.T@b
    changed=b.T@matrix@b
    # These dyadic calculations are exact at the registered input precision.
    assert np.array_equal(inverse.T@changed@inverse,matrix)
    vals,vecs=scipy.linalg.eigh(changed,metric,driver="gvd")
    physical_vectors=b@vecs
    proof=certify(matrix,vals,physical_vectors)
    original=certify(matrix,values,vectors)
    assert all(abs(float(a)-float(c)) <= add_up(proof["eigenvalue_error_bound"],original["eigenvalue_error_bound"])
               for a,c in zip(vals,values))
    alternative,alternative_vectors=scipy.linalg.eigh(matrix,driver="evr")
    second=certify(matrix,alternative,alternative_vectors)
    assert all(abs(float(a)-float(c)) <= add_up(second["eigenvalue_error_bound"],original["eigenvalue_error_bound"])
               for a,c in zip(alternative,values))
    return {"basis_change":"complete unimodular dyadic pencil",
            "exact_input_reconstruction":True,
            "generalized_eigenvalue_error":proof["eigenvalue_error_bound"],
            "alternate_eigenvalue_error":second["eigenvalue_error_bound"],
            "all_intervals_agree":True}


def protected_and_null_controls(root):
    packet=json.loads((root/"algorithms/physical_diagnostic_20261204/half-bps-control.json").read_text())
    g=np.array([[int(v) for v in row] for row in packet["radial_gram"]],dtype=np.float64)
    c=np.array([[int(v) for v in row] for row in packet["product_radial_gram"]],dtype=np.float64)
    values,vectors=scipy.linalg.eigh(c,g,driver="gvd")
    # The invariant-radial independent proof gives this exact diagonal pencil.
    change=np.array([[1.,-1./24],[0.,1.]])
    assert np.max(np.abs(change.T@g@change-np.diag([46080.,6720.]))) < 2.0**-30
    assert max(abs(float(values[0])-40),abs(float(values[1])-112)) < 2.0**-35
    assert np.max(np.abs(vectors.T@g@vectors-np.eye(2))) < 2.0**-35
    residual=float(np.max(np.abs(c@vectors-g@vectors*values)))
    assert residual < 2.0**-25
    null=np.array([[1.,1.,0.,0.],[1.,1.,0.,0.],[0.,0.,2.,0.],[0.,0.,0.,3.]])
    nv,nvec=np.linalg.eigh(null)
    null_proof=certify(null,nv,nvec,require_simple=False)
    assert np.array_equal(null@np.array([1.,-1.,0.,0.]),np.zeros(4))
    assert all(lo <= wanted <= hi for lo,wanted,hi in zip(null_proof["lower"],[0,2,2,3],null_proof["upper"]))
    assert not null_proof["disjoint_intervals"]
    return {"physical_values":[float(v) for v in values],"physical_exact_values":[40,112],
            "physical_generalized_residual":residual,
            "physical_usable_gap_triples":0,"physical_spacing_inference":False,
            "null_exact_rank":3,"null_exact_vector":[1,-1,0,0],
            "null_error_bound":null_proof["eigenvalue_error_bound"],
            "degenerate_spacing_sample_rejected":True}


def exact_binomial(errors,n,error_denominator):
    numerator=sum(math.comb(n,j)*(error_denominator-1)**(n-j) for j in range(errors+1))
    denominator=error_denominator**n
    return {"errors":errors,"trials":n,"tail_numerator":str(numerator),
            "tail_denominator":str(denominator),"alpha_numerator":1,"alpha_denominator":40,
            "error_probability_numerator":1,"error_probability_denominator":error_denominator,
            "passes":40*numerator<=denominator}


def main():
    global RUN_STARTED
    parser=argparse.ArgumentParser()
    parser.add_argument("--registration-sha",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    here=Path(__file__).resolve().parent
    root=here.parents[1]
    assert not args.out.exists() or not list(args.out.iterdir()), "Output directory must be empty"
    args.out.mkdir(parents=True,exist_ok=True)
    RUN_STARTED = True
    start_wall=time.monotonic_ns(); start_cpu=0
    resource.setrlimit(resource.RLIMIT_CPU,(600,601))
    resource.setrlimit(resource.RLIMIT_AS,(2147483648,2147483648))
    def cpu_limit(signum, frame):
        raise RuntimeError("Registered CPU cap reached; completed records are preserved")
    signal.signal(signal.SIGXCPU,cpu_limit)
    plan,hashes=registered_files(root,here,args.registration_sha)
    assert plan["matrix_dimension"]==128 and plan["independent_trials_per_reference"]==1024
    physical_input=root/plan["protected_physical_benchmark"]["input"]
    assert hashlib.sha256(physical_input.read_bytes()).hexdigest()==plan["protected_physical_benchmark"]["sha256"]
    seeds=json.loads((here/"SEEDS.json").read_text())
    assert set(seeds)=={"wigner","poisson"}
    assert all(len(seeds[kind])==1024 for kind in seeds)
    assert all(len(bytes.fromhex(seed))==32 for entries in seeds.values() for seed in entries)
    assert plan["statistic"]["threshold_rational"]==[12,25]
    assert plan["acceptance"]["maximum_false_positive_probability"]==[1,100]
    assert plan["acceptance"]["minimum_power"]==[9,10]
    scope_file=root/plan["frozen_scope"]["path"]
    assert hashlib.sha256(scope_file.read_bytes()).hexdigest()==plan["frozen_scope"]["sha256"]
    scope=json.loads(scope_file.read_text())["chaos"]
    assert scope["calibration_maximum_false_positive_probability"]=={"numerator":1,"denominator":100}
    assert scope["calibration_minimum_power_against_declared_finite_models"]=={"numerator":9,"denominator":10}
    assert exact_binomial(4,1024,100)["passes"] and not exact_binomial(5,1024,100)["passes"]
    assert exact_binomial(83,1024,10)["passes"] and not exact_binomial(84,1024,10)["passes"]
    n=plan["matrix_dimension"]
    progress={"status":"running","registration_sha":args.registration_sha,"completed":0}
    (args.out/"progress.json").write_text(json.dumps(progress,indent=2)+"\n")
    controls=protected_and_null_controls(root)
    records=[]
    symmetry_controls={}
    errors={"wigner":0,"poisson":0}
    corruption_rejected=False
    for kind in ["wigner","poisson"]:
        for index,seed in enumerate(seeds[kind]):
            assert time.process_time_ns()-start_cpu < 580_000_000_000,"Prospective CPU budget exhausted"
            attempt={"reference":kind,"index":index,
                     "seed_sha256":hashlib.sha256(bytes.fromhex(seed)).hexdigest(),
                     "stage":"input generation"}
            progress["attempt"]=attempt.copy()
            (args.out/"progress.json").write_text(json.dumps(progress,indent=2)+"\n")
            (args.out/"current_attempt.json").write_text(json.dumps(attempt,indent=2)+"\n")
            matrix,digest,extra=generate(kind,seed,n)
            attempt.update({"input_sha256":digest,"input_metadata":extra,"stage":"eigensystem"})
            (args.out/"current_attempt.json").write_text(json.dumps(attempt,indent=2)+"\n")
            values,vectors=np.linalg.eigh(matrix)
            attempt.update({"eigenvalues_hex":[float(v).hex() for v in values],"stage":"certification"})
            (args.out/"current_attempt.json").write_text(json.dumps(attempt,indent=2)+"\n")
            proof=certify(matrix,values,vectors)
            assert proof["lower"][0] > 0,"Reference positivity was not certified"
            ratios=ratio_interval(proof)
            if index==0:
                first_values=values.copy();first_vectors=vectors.copy();first_proof=proof
            if index==1:
                symmetry_controls[kind]=common_commutant_certificate(first_values,first_vectors,first_proof,matrix)
            if kind=="poisson":
                ideal=np.array(extra["original_level_integers"],dtype=float)*2.0**-40+1
                bound=add_up(proof["eigenvalue_error_bound"],extra["ideal_level_displacement_bound"])
                assert max(abs(float(a)-float(b)) for a,b in zip(values,ideal)) <= bound
            wanted="random" if kind=="wigner" else "structured"
            errors[kind]+=int(ratios["decision"]!=wanted)
            secondary=extra_checks(matrix,values,vectors) if index<4 else None
            if kind=="wigner" and index==0:
                corrupt=values.copy();corrupt[-1]+=1/1000
                bad=certify(matrix,corrupt,vectors,require_simple=False)
                corruption_rejected=bad["eigenvalue_error_bound"]>1/10000
                assert corruption_rejected
            record={"reference":kind,"index":index,"input_sha256":digest,
                    "eigenvalues_hex":[float(v).hex() for v in values],
                    "certificate":proof,"statistic":ratios,"input_metadata":extra,
                    "independent_solver_and_basis":secondary}
            records.append(record)
            with (args.out/"records.jsonl").open("a") as checkpoint:
                checkpoint.write(json.dumps(record,separators=(",",":"))+"\n")
                checkpoint.flush()
                os.fsync(checkpoint.fileno())
            progress["completed"]+=1
            progress["attempt"]["stage"]="complete and flushed"
            progress["cpu_seconds"]=(time.process_time_ns()-start_cpu)/1_000_000_000
            (args.out/"progress.json").write_text(json.dumps(progress,indent=2)+"\n")
    tails={"false_positives":exact_binomial(errors["poisson"],1024,100),
           "missed_random_references":exact_binomial(errors["wigner"],1024,10)}
    result={"schema":"matched-reference-calibration-result-v2","registration_sha":args.registration_sha,
            "registration_files_sha256":hashes,"plan_sha256":hashes["PLAN.json"],
            "matrix_dimension":n,"trials_per_reference":1024,"raw_spectra":records,
            "exact_binomial_tests":tails,"controls":controls,"symmetry_controls":symmetry_controls,
            "corrupted_eigenvalue_rejected":corruption_rejected,
            "target_spectrum_computed":False,
            "sampling_qualification":plan["acceptance"]["sampling_model"],
            "frozen_scope":plan["frozen_scope"],
            "statistic_threshold_rational":[12,25],
            "environment":{"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,
                           "cpu_affinity":sorted(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else None,
                           "BLAS_threads":1},
            "cpu_seconds":(time.process_time_ns()-start_cpu)/1_000_000_000,
            "wall_seconds":(time.monotonic_ns()-start_wall)/1_000_000_000,
            "max_rss_kib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "calibration_passed":all(t["passes"] for t in tails.values())}
    from independent_statistics import verify
    independent=verify(result)
    (args.out/"independent.json").write_text(json.dumps(independent,indent=2)+"\n")
    child=resource.getrusage(resource.RUSAGE_CHILDREN)
    result["cpu_seconds"]=(time.process_time_ns()-start_cpu)/1_000_000_000+child.ru_utime+child.ru_stime
    result["wall_seconds"]=(time.monotonic_ns()-start_wall)/1_000_000_000
    result["independent_statistics_receipt"]=independent
    assert result["cpu_seconds"]<600
    payload=json.dumps(result,indent=2)+"\n"
    assert sum(p.stat().st_size for p in args.out.iterdir() if p.is_file())+len(payload.encode())<plan["resource_limits"]["artifact_bytes"]
    (args.out/"RESULTS.json").write_text(payload)
    progress.update({"status":"complete","calibration_passed":result["calibration_passed"],
                     "cpu_seconds":result["cpu_seconds"],"results_sha256":hashlib.sha256(payload.encode()).hexdigest()})
    (args.out/"progress.json").write_text(json.dumps(progress,indent=2)+"\n")
    print(json.dumps({k:result[k] for k in ["calibration_passed","cpu_seconds","wall_seconds","max_rss_kib"]},sort_keys=True))
    print(json.dumps({"false_positives":errors["poisson"],"misses":errors["wigner"],"trials_each":1024}))


if __name__=="__main__":
    try:
        main()
    except BaseException as error:
        if RUN_STARTED and "--out" in sys.argv:
            output=Path(sys.argv[sys.argv.index("--out")+1])
            if output.exists():
                failure={"status":"failed","exception":type(error).__name__,"message":str(error),
                         "completed_records":"records.jsonl","attempt_context":"current_attempt.json"}
                (output/"failure.json").write_text(json.dumps(failure,indent=2)+"\n")
                path=output/"progress.json"
                if path.exists():
                    state=json.loads(path.read_text());state.update(failure)
                    path.write_text(json.dumps(state,indent=2)+"\n")
        raise
