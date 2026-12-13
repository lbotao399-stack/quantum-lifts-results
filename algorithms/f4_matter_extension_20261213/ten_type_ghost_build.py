"""Rebuild every native adjoint ghost component for the ten-type equation."""
import argparse
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import monotonic_ns

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--all",type=Path,default=HERE/"data/ten-type-ghost-all.txt.gz")
    parser.add_argument("--selected",type=Path,default=HERE/"data/ten-type-ghost-selected.txt")
    parser.add_argument("--output",type=Path,default=HERE/"ten-type-ghost-build.json")
    args=parser.parse_args();started=monotonic_ns();work=args.work.resolve();work.mkdir(parents=True,exist_ok=True)
    affinity=min(os.sched_getaffinity(0))
    def limits():
        os.sched_setaffinity(0,{affinity})
        resource.setrlimit(resource.RLIMIT_AS,(12884901888,)*2)
        resource.setrlimit(resource.RLIMIT_FSIZE,(2147483648,)*2)
    receipts=[]
    def run(stage,command):
        before=resource.getrusage(resource.RUSAGE_CHILDREN);start=monotonic_ns()
        with (work/(stage+".stdout")).open("w") as out,(work/(stage+".stderr")).open("w") as err:
            result=subprocess.run(command,cwd=work,stdout=out,stderr=err,preexec_fn=limits,timeout=120)
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        receipts.append({"stage":stage,"exit_code":result.returncode,"elapsed_nanoseconds":monotonic_ns()-start,
                         "reported_user_seconds":repr(after.ru_utime-before.ru_utime),
                         "reported_system_seconds":repr(after.ru_stime-before.ru_stime),
                         "children_peak_resident_kib":after.ru_maxrss})
        assert result.returncode==0,(stage,(work/(stage+".stderr")).read_text())
    source=HERE/"data/marked-ghosts.txt.gz"
    assert sha256(source.read_bytes()).hexdigest()=="94beeb117dcfa05263aa99ad6ce9129b465f956e6f44a67fcc53333cf4bf28a4"
    (work/"marked-ghosts.txt").write_bytes(gzip.decompress(source.read_bytes()))
    run("native",[sys.executable,"-B",str(ROOT/"algorithms/f4_seventh_extension_20261212/prepare.py")])
    run("compile",["g++","-std=c++17","-O3",str(HERE/"ten_type_ghost.cpp"),"-lgmpxx","-lgmp","-o","ten-type-ghost"])
    run("produce",[str(work/"ten-type-ghost"),"marked-ghosts.txt","ten-ghost-all.txt","ten-ghost-selected.txt"])
    raw=(work/"ten-ghost-all.txt").read_bytes();args.all.parent.mkdir(parents=True,exist_ok=True)
    args.all.write_bytes(gzip.compress(raw,mtime=0));args.selected.write_bytes((work/"ten-ghost-selected.txt").read_bytes())
    sources=[Path(__file__),HERE/"ten_type_ghost.cpp",HERE/"scalar_pilot.cpp",
             ROOT/"algorithms/f4_seventh_extension_20261212/core.h",
             ROOT/"algorithms/f4_seventh_extension_20261212/big.h",
             ROOT/"algorithms/f4_seventh_extension_20261212/exactscalar.h"]
    receipt={"producer_passed":True,"all_input_types":10,"all_ghost_columns":18,"possible_input_variables":1117,
             "all_adjoint_output_types":171,"all_colours_matched_per_type":52,
             "input_sha256":sha256(source.read_bytes()).hexdigest(),
             "source_sha256":{str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources},
             "output_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in (args.all,args.selected)},
             "all_uncompressed_sha256":sha256(raw).hexdigest(),"all_uncompressed_bytes":len(raw),
             "all_compressed_bytes":args.all.stat().st_size,"stages":receipts,"elapsed_nanoseconds":monotonic_ns()-started,
             "scope":"All literal ghost constants for the complete ten-type output equation. No scalar or coupled rank is asserted.","score_credit":0}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n");print(json.dumps(receipt),flush=True)


if __name__=="__main__":main()
