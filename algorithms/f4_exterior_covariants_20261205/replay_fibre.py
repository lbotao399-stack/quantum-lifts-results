"""Measure the F4 predecessor solve from the native cochain recipes through direct verification."""
import argparse
import fcntl
import gzip
from hashlib import file_digest, sha256
import json
import os
from pathlib import Path
import subprocess
import sys
import time


HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
FIRST = 20261208500
FAMILIES = ("third-3332","third-4331","3322-sym","4222-alt","433-sym","442-alt",
            "3331-alt","3331-sym","4321-alt","4321-sym")


def record(path, value):
    tmp = path.with_suffix(".writing")
    tmp.write_text(json.dumps(value,indent=2)+"\n")
    tmp.replace(path)


def mathematical_digest(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path,"rb") as stream:
        return file_digest(stream,"sha256").hexdigest()


def pack_middle(folder, shape, out):
    from integral_solutions import write_array
    if shape == "4431":
        import numpy as np
        with np.load(folder/"square.npz",allow_pickle=False) as f:
            values = f["square"]
    else:
        from rational_separator import evaluation_table
        values = evaluation_table(folder/"middle-4332",43,shape)
    write_array(out,values)


def steps(work):
    from rational_image import resolved_terms
    reference = (DATA/"rational",DATA/"integral")
    products = (work/"first",work/"second")
    for k,(shape,points) in enumerate((("4431",46),("4332",43))):
        middle = work/("middle-"+shape)
        for kind in ("traces","graphs"):
            yield f"middle-{shape}-{kind}", ["integer_frame.py","--shape",shape,"--first",FIRST,
                  "--last",FIRST+points,"--kind",kind,"--folder",middle]
        if k == 0:
            yield "separator", ["rational_separator.py","--folder",middle,"--points",points,
                  "--frame",work/"square.npz","--write",work/"detector.json.gz"]
        yield "pack-middle-"+shape, ["replay_fibre.py","pack-middle",work,shape,products[k]/"middle.i64.gz"]
        for family in FAMILIES:
            # A structurally absent component is checked by the transport and completeness tests.
            archive = family+".i64.gz"
            if not resolved_terms(family)[k]:
                continue
            cache = work/f"components-{k}"/family
            for kind in ("traces","graphs"):
                yield f"action-{k}-{family}-{kind}", ["integer_images.py","--component",k,"--family",family,
                      "--first",FIRST,"--last",FIRST+43,"--kind",kind,"--folder",cache]
            if k == 0:
                yield "pack-first-"+family, ["integer_obstruction.py","assemble","--family",family,
                      "--detector",work/"detector.json.gz","--checkpoint",cache,"--archive",products[k]/archive]
                yield "pair-"+family, ["integer_obstruction.py","test","--family",family,
                      "--detector",work/"detector.json.gz","--archive",products[k]/archive]
            else:
                yield "pack-second-"+family, ["integral_solutions.py","pack","--family",family,
                      "--checkpoints",cache,"--points",43,"--out",products[k]/archive]
        yield "compare-"+shape, ["replay_fibre.py","compare",products[k],reference[k]]
    yield "product", ["integer_obstruction.py","product","--detector",work/"detector.json.gz","--write",work/"product.json"]
    for k,source in enumerate(products):
        args = ["--sparse-middle",source/"middle.i64.gz","--second",source] if k else []
        yield f"transport-{k}", ["integral_transport.py","--component",k,*args,"--write",work/f"transport-{k}.json"]
    yield "frame", ["integral_solutions.py","frame","--second",products[1],"--points",43,"--out",work/"frame"]
    yield "solve", ["solve_fibre.py","--frame",work/"frame","--free",DATA/"integral/all-free.json","--out",work/"solved"]
    yield "direct", ["check_fibre.py","--free",DATA/"integral/all-free.json","--solved",work/"solved",
          "--second",products[1],"--second-record",work/"transport-1.json","--write",work/"direct.json"]
    yield "closed-middle", ["middle_coordinates.py","decompose","--frame",work/"frame",
          "--middle",DATA/"integral/product-coordinates.json.gz","--out",work/"product-decomposition.json.gz"]
    for k in range(2):
        det = (work/"detector.json.gz") if k == 0 else DATA/"integral/tests.json.gz"
        prefix = "review-" if k == 0 else "second-review-"
        for name in ("middle",*FAMILIES):
            archive = products[k]/(name+".i64.gz")
            if name != "middle" and not resolved_terms(name)[k]:
                continue
            for kind in ("traces","graphs"):
                if name == "middle":
                    args = ["review_integer_middle.py","--kind",kind,"--frame",archive]
                    stem = "middle-"+kind
                else:
                    args = ["review_integer_"+kind+".py","--family",name,"--archive",archive]
                    stem = kind+"-"+name
                yield f"review-{k}-{stem}", [*args,"--component",k,"--detector",det,
                      "--checkpoint",work/(prefix+stem+".json")]
    yield "first-review", ["review_receipts.py","--replays",work]
    yield "second-review", ["review_integral.py","--replays",work]
    yield "product-review", ["review_rational.py","--replay-product"]
    yield "all-free-residuals", ["homogeneous.py"]


def run(work):
    work.mkdir(parents=True,exist_ok=True)
    for name in ("first","second","logs"):
        (work/name).mkdir(exist_ok=True)
    receipts = work/"costs.json"
    results = json.loads(receipts.read_bytes()) if receipts.exists() else []
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",OMP_NUM_THREADS="1")
    for i,(label,args) in enumerate(steps(work)):
        cmd = [sys.executable,"-B",*map(str,args)]
        script_digest = sha256((HERE/args[0]).read_bytes()).hexdigest()
        if i < len(results):
            old = results[i]
            if (old["stage"],old["command"],old["script_sha256"]) != (label,cmd,script_digest):
                raise ValueError("Checkpoint differs from its original command or solver")
            continue
        begin = time.monotonic()
        with (work/"logs"/(label+".log")).open("wb") as log:
            process = subprocess.Popen(cmd,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
            _,status,usage = os.wait4(process.pid,0)
            process.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.monotonic()-begin
        result = {"stage":label,"command":cmd,"script_sha256":script_digest,"exit":process.returncode,
                  "elapsed_seconds":elapsed,"user_seconds":usage.ru_utime,"system_seconds":usage.ru_stime,
                  "peak_rss_bytes":usage.ru_maxrss*(1 if sys.platform=="darwin" else 1024)}
        if process.returncode:
            record(work/(label+"-failure.json"),result)
            raise RuntimeError(f"Stage {label} failed; see {work/'logs'/(label+'.log')}")
        results.append(result)
        record(receipts,results)
        print(i+1,label,flush=True)
    for new,old in ((work/"direct.json",DATA/"integral/review-fibre.json"),
                    (work/"product-decomposition.json.gz",DATA/"integral/product-decomposition.json.gz")):
        if mathematical_digest(new) != mathematical_digest(old):
            raise ArithmeticError("The complete solver result differs from the published certificate")
    record(work/"resource-result.json",{"stages":len(results),"total_child_cpu_seconds":
           sum(r["user_seconds"]+r["system_seconds"] for r in results),
           "peak_child_rss_bytes":max(r["peak_rss_bytes"] for r in results),
           "costs_sha256":mathematical_digest(receipts),"direct":json.loads((work/"direct.json").read_bytes())})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_subparsers(dest="task",required=True)
    cmd.add_parser("run").add_argument("work",type=Path)
    pack = cmd.add_parser("pack-middle")
    pack.add_argument("work",type=Path)
    pack.add_argument("shape",choices=("4431","4332"))
    pack.add_argument("out",type=Path)
    compare = cmd.add_parser("compare")
    compare.add_argument("folder",type=Path)
    compare.add_argument("reference",type=Path)
    a = p.parse_args()
    if a.task == "pack-middle":
        pack_middle(a.work,a.shape,a.out)
    elif a.task == "compare":
        expected = sorted(f.name for f in a.reference.glob("*.i64.gz"))
        if sorted(f.name for f in a.folder.glob("*.i64.gz")) != expected:
            raise ValueError("The native component inventory is incomplete")
        for name in expected:
            if mathematical_digest(a.folder/name) != mathematical_digest(a.reference/name):
                raise ArithmeticError("Fresh integral values differ for "+name)
    else:
        a.work.mkdir(parents=True,exist_ok=True)
        with (a.work/"run.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            run(a.work.resolve())
