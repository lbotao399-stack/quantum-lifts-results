"""Distinct bounded continuation; original receipts remain immutable.

The mathematical implementations are unchanged. Completed native stages and
complete factors are reused; the failed transfer stage is fully replayed.
"""
import argparse
from datetime import datetime
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

HERE=Path(__file__).resolve().parent
TYPES={"0006":37,"0008":2,"0015":44,"0024":39,"0104":118,
       "1014":100,"1015":16,"1104":51,"2004":113,"2006":5}


def digest(path):
    result=sha256()
    with path.open("rb") as stream:
        while chunk:=stream.read(1<<20):result.update(chunk)
    return result.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--registration",type=Path,required=True)
    args=parser.parse_args();work=args.work.resolve();reg=json.loads(args.registration.read_text())
    deadline=datetime.fromisoformat(reg["overall_deadline_utc"]).timestamp();limits=reg["resource_ceiling"]
    for name,value in reg["source_sha256"].items():assert digest(HERE/name)==value,name
    affinity=min(os.sched_getaffinity(0));os.sched_setaffinity(0,{affinity});measurements=[]
    def child_limits():
        os.sched_setaffinity(0,{affinity});resource.setrlimit(resource.RLIMIT_AS,(limits["per_process_address_space_bytes"],)*2)
        resource.setrlimit(resource.RLIMIT_FSIZE,(limits["single_file_bytes"],)*2)
    def run(stage,command):
        remaining=deadline-time.time();assert remaining>0,"original overall elapsed ceiling reached"
        before=resource.getrusage(resource.RUSAGE_CHILDREN);started=time.monotonic_ns();reason=None
        with (work/(stage+".log")).open("w") as out,(work/(stage+".stderr")).open("w") as err:
            process=subprocess.Popen(command,cwd=work,stdout=out,stderr=err,preexec_fn=child_limits)
            while True:
                try:code=process.wait(timeout=min(5,max(0.1,remaining)))
                except subprocess.TimeoutExpired:
                    remaining=deadline-time.time();size=sum(p.stat().st_size for p in work.rglob("*") if p.is_file())
                    if remaining<=0 or size>limits["task_data_bytes"]:
                        reason="overall elapsed ceiling" if remaining<=0 else "task-data ceiling"
                        process.kill();code=process.wait();break
                    continue
                break
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        receipt={"stage":stage,"exit_code":code,"resource_stop":reason,"elapsed_nanoseconds":time.monotonic_ns()-started,
                 "reported_user_seconds":repr(after.ru_utime-before.ru_utime),"reported_system_seconds":repr(after.ru_stime-before.ru_stime),
                 "children_peak_resident_kib":after.ru_maxrss}
        measurements.append(receipt);(work/(stage+"-resource.json")).write_text(json.dumps(receipt,indent=2)+"\n")
        print(json.dumps(receipt),flush=True);assert code==0,(stage,reason,(work/(stage+".stderr")).read_text()[-2000:])
    def completed(label,stage):
        for prefix in ("phase2-","spec-","resume-",""):
            path=work/(prefix+label+"-"+stage+"-resource.json")
            if path.exists() and json.loads(path.read_text())["exit_code"]==0:return path
        return None
    def compress(label):
        receipt=work/("phase2-"+label+"-compression.json");records={}
        for path in sorted((work/label).glob("candidate-*.txt"))+sorted((work/label).glob("transfer-*.txt")):
            assert time.time()<deadline,"overall ceiling during verified lossless compression"
            value=digest(path);size=path.stat().st_size;destination=path.with_suffix(path.suffix+".gz")
            with path.open("rb") as source,destination.open("wb") as raw:
                with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0,compresslevel=1) as output:
                    while chunk:=source.read(1<<20):output.write(chunk)
            check=sha256()
            with gzip.open(destination,"rb") as source:
                while chunk:=source.read(1<<20):check.update(chunk)
            assert check.hexdigest()==value
            records[path.name]={"uncompressed_sha256":value,"uncompressed_bytes":size,
                                "compressed_sha256":digest(destination),"compressed_bytes":destination.stat().st_size}
            path.unlink()
        receipt.write_text(json.dumps({"files":records,"all_round_trips_checked":True},indent=2)+"\n")
    for name,source in (("factored","ten_type_factored.cpp"),("transfer-check","ten_type_transfer_check.cpp")):
        run("phase2-compile-"+name,["g++","-std=c++17","-O3",str(HERE/source),"-lgmpxx","-lgmp","-o","ten-type-"+name])
    records=[]
    for label,count in TYPES.items():
        arguments=[*label,str(count),label]
        for stage in ("generate","select","kernel"):
            if completed(label,stage):continue
            command=([sys.executable,"-B",str(HERE/"ten_type_kernel.py"),str(work/label)] if stage=="kernel"
                     else [str(work/"ten-type-scalar"),stage,*arguments])
            run("phase2-"+label+"-"+stage,command)
        membership=completed(label,"assemble")
        if not membership:
            if not completed(label,"transfer-check"):
                run("phase2-"+label+"-transfer-check",[str(work/"ten-type-transfer-check"),str(work/label)])
            membership=completed(label,"transfer-check")
        if not completed(label,"factor"):
            run("phase2-"+label+"-factor",[str(work/"ten-type-factored"),"factor",*arguments])
        kernel_receipt=json.loads((work/label/"kernel-receipt.json").read_text())
        header=(work/label/"marked-factored.txt").open().readline();columns,rows=map(int,header.split());assert columns==count
        records.append({"input_weight":list(map(int,label)),"complete_scalar_copies":count,
                        "scalar_kernel_receipt":kernel_receipt,"full_native_transfer_receipt":membership.name,
                        "complete_marked_spectator_rows":rows,"marked_factor_sha256":digest(work/label/"marked-factored.txt")})
        (work/"phase2-progress.json").write_text(json.dumps({"completed_types":records,"rank_claim":None,"score_credit":0},indent=2)+"\n")
        compress(label)
    (work/"phase2-result.json").write_text(json.dumps({"producer_passed":True,"complete_ten_types":True,
        "original_variables":1117,"complete_scalar_copies":525,"complete_spectator_types":53,"complete_spectator_copies":202,
        "records":records,"measurements":measurements,"overall_deadline_utc":reg["overall_deadline_utc"],
        "scope":"Complete native scalar kernels and marked equation in all202spectator-copy coordinates with explicit inverse. Independent checks and the complete coupled kernel remain required.","score_credit":0},indent=2)+"\n")


if __name__=="__main__":main()
