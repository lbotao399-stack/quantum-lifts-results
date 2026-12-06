"""Measure fresh single-process runs of the preregistered two-impurity tasks."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import time


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def measure(args, env, label, out):
    start=time.monotonic_ns()
    pid=os.posix_spawn(args[0],args,env)
    _,status,usage=os.wait4(pid,0)
    end=time.monotonic_ns()
    user_us=round(usage.ru_utime*1000000)
    system_us=round(usage.ru_stime*1000000)
    result=dict(implementation=label,exit=os.waitstatus_to_exitcode(status),
                wall_ns=end-start,user_us=user_us,system_us=system_us,cpu_us=user_us+system_us,
                peak_rss_bytes=usage.ru_maxrss*(1 if sys.platform=="darwin" else 1024))
    if result["exit"]==0:
        result.update(answer_sha256=digest(out/"answer.json"),certificate_sha256=digest(out/"certificate.json"))
        stages=json.loads((out/"stages.json").read_bytes())
        remainder=1000*result["cpu_us"]-sum(stages.values())
        if min(stages.values())<0 or remainder<0:
            raise ArithmeticError("Stage CPU exceeds the accounted child-process total")
        stages["startup_assembly_and_exit"]=remainder
        result["stage_cpu_ns"]=stages
    return result


def run(repository,libraries,binary,folder,source_pin,pilot):
    here=Path(__file__).resolve().parent
    folder.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
             MKL_NUM_THREADS="1",BLIS_NUM_THREADS="1",PYTHONHASHSEED="0",PYTHONDONTWRITEBYTECODE="1")
    production_pin=subprocess.check_output(["git","-C",str(repository),"rev-parse","HEAD"],text=True).strip()
    if production_pin!="c778cd7c3ceb72ad8082d791b2aee5f0df082164":
        raise ValueError("Use the registered native colour checkout")
    records=[]
    result=dict(source_commit=source_pin,registration_commit="7fedd82bf641a777ef03d26c585f242dc50cb5e2",
                production_commit=production_pin,machine=[os.uname().sysname,os.uname().release,os.uname().machine],
                python=sys.version.splitlines()[0],binary_sha256=digest(binary),
                scientific_sources={p:digest(here/p) for p in ("two_impurity_reference.py","two_impurity.py",
                                   "two_impurity_native.cpp","two_impurity_trials.py","two_impurity_timing.py","cartan_products.py",
                                   "characters.py","two_flavours.py","review.py","review_compressed.py")},
                single_thread_environment={k:env[k] for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS",
                                                              "VECLIB_MAXIMUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS")},
                native_reference_libraries={p.name:digest(p) for p in sorted(libraries.glob("*_p1000003.dylib"))},
                pilot=pilot,trials=records)
    for trial in range(1,(1 if pilot else 5)+1):
        for group in ("G2","Sp3"):
            order=(["published","direct","native","python-check"] if pilot else
                   (["direct","native","python-check","native-control"] if trial%2 else
                    ["native","direct","native-control","python-check"]))
            first=None
            for label in order:
                out=folder/f"{trial}-{group}-{label}"
                if label in ("native","native-control"):
                    args=[str(binary),group,str(out),"18","22","26","30"]
                elif label=="python-check":
                    args=[sys.executable,"-B",str(here/"two_impurity.py"),"--group",group,"--out",str(out)]
                else:
                    args=[sys.executable,"-B",str(here/"two_impurity_reference.py"),"--repository",str(repository),
                          "--libraries",str(libraries),"--group",group,"--characters",label,"--out",str(out)]
                row=measure(args,env,label,out)
                row.update(group=group,pair=trial)
                records.append(row)
                (folder/"receipts.json").write_text(json.dumps(result,indent=2)+"\n")
                if row["exit"]: raise RuntimeError(("Failed calculation",trial,group,label))
                if first is not None and (first/"answer.json").read_bytes()!=(out/"answer.json").read_bytes():
                    raise ArithmeticError("The mathematical outputs differ")
                if first is None: first=out
                print(trial,group,label,row["cpu_us"],row["peak_rss_bytes"],flush=True)
            comparisons=(("published","direct"),("native","python-check")) if pilot else (
                ("native","python-check"),("native-control","python-check"))
            for a,b in comparisons:
                x,y=(folder/f"{trial}-{group}-{k}"/"certificate.json" for k in (a,b))
                if x.read_bytes()!=y.read_bytes(): raise ArithmeticError("Independent certificate mismatch")
    if not pilot:
        summary={}
        for group in ("G2","Sp3"):
            summary[group]={}
            for reference,native in (("direct","native"),("python-check","native-control")):
                old,new=([r for r in records if r["group"]==group and r["implementation"]==label]
                         for label in (reference,native))
                if len({r["answer_sha256"] for r in old+new})!=1 or any(
                        len({r["certificate_sha256"] for r in side})!=1 for side in (old,new)):
                    raise ArithmeticError("The repeated fresh outputs differ")
                ref_cpu,new_cpu=(median(r["cpu_us"] for r in side) for side in (old,new))
                ref_rss=min(r["peak_rss_bytes"] for r in old)
                new_rss=max(r["peak_rss_bytes"] for r in new)
                summary[group][reference]=dict(reference_median_cpu_us=ref_cpu,new_median_cpu_us=new_cpu,
                                              reference_min_peak_bytes=ref_rss,new_max_peak_bytes=new_rss,
                                              passed=10*new_cpu<=ref_cpu and new_rss<=ref_rss)
        result["comparisons"]=summary
    (folder/"receipts.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","binary","out"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--source-pin",required=True)
    p.add_argument("--pilot",action="store_true")
    a=p.parse_args()
    receipt=run(a.repository.resolve(),a.libraries.resolve(),a.binary.resolve(),a.out.resolve(),a.source_pin,a.pilot)
    print(receipt.get("comparisons",{}),flush=True)
