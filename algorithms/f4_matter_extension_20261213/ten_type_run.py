"""Bounded complete native ten-type scalar and marked-equation campaign.

Each original type and all of its columns remain recorded. Resource stops
leave their outputs and failed receipts in place and certify no rank.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
TYPES={"0006":37,"0008":2,"0015":44,"0024":39,"0104":118,
       "1014":100,"1015":16,"1104":51,"2004":113,"2006":5}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--types",nargs="+",choices=list(TYPES),default=list(TYPES))
    parser.add_argument("--seconds",type=int,default=3600)
    args=parser.parse_args();assert 0<args.seconds<=3600
    work=args.work.resolve();work.mkdir(parents=True,exist_ok=True)
    registration=json.loads((HERE/"TEN_TYPE_REGISTRATION.json").read_text())
    limits=registration["resource_ceiling"]
    start=time.monotonic();measurements=[]
    source_paths=[HERE/"ten_type_scalar.cpp",HERE/"ten_type_kernel.py",HERE/"ten_type_run.py",
                  HERE/"scalar_pilot.cpp",ROOT/"algorithms/f4_seventh_extension_20261212/core.h",
                  ROOT/"algorithms/f4_seventh_extension_20261212/big.h",
                  ROOT/"algorithms/f4_seventh_extension_20261212/exactscalar.h"]
    pins={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in source_paths}
    (work/"campaign.json").write_text(json.dumps({"types":args.types,"seconds":args.seconds,
        "resource_ceiling":limits,"source_sha256":pins,"score_credit":0},indent=2)+"\n")
    affinity=min(os.sched_getaffinity(0))
    def child_limits():
        os.sched_setaffinity(0,{affinity})
        resource.setrlimit(resource.RLIMIT_AS,(limits["per_process_address_space_bytes"],)*2)
        resource.setrlimit(resource.RLIMIT_FSIZE,(limits["single_file_bytes"],)*2)

    def run(stage,command):
        remaining=args.seconds-(time.monotonic()-start)
        assert remaining>0,"registered elapsed ceiling reached"
        before=resource.getrusage(resource.RUSAGE_CHILDREN);began=time.monotonic_ns()
        reason=None
        with (work/(stage+".log")).open("w") as output,(work/(stage+".stderr")).open("w") as errors:
            process=subprocess.Popen(command,cwd=work,stdout=output,stderr=errors,preexec_fn=child_limits)
            while True:
                try:code=process.wait(timeout=min(5,max(0.1,remaining)))
                except subprocess.TimeoutExpired:
                    remaining=args.seconds-(time.monotonic()-start)
                    size=sum(path.stat().st_size for path in work.rglob("*") if path.is_file())
                    if remaining<=0 or size>limits["task_data_bytes"]:
                        reason="elapsed ceiling" if remaining<=0 else "task-data ceiling"
                        process.kill();code=process.wait();break
                    continue
                break
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        receipt={"stage":stage,"exit_code":code,"resource_stop":reason,
                 "elapsed_nanoseconds":time.monotonic_ns()-began,
                 "reported_user_seconds":repr(after.ru_utime-before.ru_utime),
                 "reported_system_seconds":repr(after.ru_stime-before.ru_stime),
                 "children_peak_resident_kib":after.ru_maxrss}
        measurements.append(receipt)
        (work/(stage+"-resource.json")).write_text(json.dumps(receipt,indent=2)+"\n")
        print(json.dumps(receipt),flush=True)
        assert code==0,(stage,reason,(work/(stage+".stderr")).read_text()[-3000:])

    run("native",[sys.executable,"-B",str(ROOT/"algorithms/f4_seventh_extension_20261212/prepare.py")])
    run("compile",["g++","-std=c++17","-O3",str(HERE/"ten_type_scalar.cpp"),"-lgmpxx","-lgmp","-o","ten-type-scalar"])
    for label in args.types:
        arguments=[*label,str(TYPES[label]),label]
        for stage in ("generate","select"):
            run(label+"-"+stage,[str(work/"ten-type-scalar"),stage,*arguments])
        run(label+"-kernel",[sys.executable,"-B",str(HERE/"ten_type_kernel.py"),str(work/label)])
        for stage in ("assemble","mark"):
            run(label+"-"+stage,[str(work/"ten-type-scalar"),stage,*arguments])
    (work/"campaign-result.json").write_text(json.dumps({"producer_passed":True,"types":args.types,
        "measurements":measurements,"complete_ten_types":set(args.types)==set(TYPES),
        "scope":"Native scalar and marked-factor construction. Coupled ghost factors and independent complete equation-rank verification remain mandatory.",
        "score_credit":0},indent=2)+"\n")


if __name__=="__main__":main()
