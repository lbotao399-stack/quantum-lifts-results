"""Resume the complete ten-type campaign within its original overall ceiling.

The original failure is preserved. Completed native stages are never
restarted. Marked evaluation uses every column in bounded batches.
Completed candidate/transfer text is losslessly compressed and checked.
"""
import argparse
from datetime import datetime,timezone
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


def file_hash(path):
    result=sha256()
    with path.open("rb") as stream:
        while chunk:=stream.read(1<<20):result.update(chunk)
    return result.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--registration",type=Path,required=True)
    args=parser.parse_args();work=args.work.resolve()
    registration=json.loads(args.registration.read_text())
    deadline=datetime.fromisoformat(registration["overall_deadline_utc"]).timestamp()
    limits=registration["resource_ceiling"];batch=registration["marked_column_batch_width"]
    for name,digest in registration["resume_source_sha256"].items():assert file_hash(HERE/name)==digest,name
    affinity=min(os.sched_getaffinity(0));measurements=[]
    os.sched_setaffinity(0,{affinity})
    def child_limits():
        os.sched_setaffinity(0,{affinity})
        resource.setrlimit(resource.RLIMIT_AS,(limits["per_process_address_space_bytes"],)*2)
        resource.setrlimit(resource.RLIMIT_FSIZE,(limits["single_file_bytes"],)*2)

    def run(stage,command):
        remaining=deadline-time.time();assert remaining>0,"original overall elapsed ceiling reached"
        before=resource.getrusage(resource.RUSAGE_CHILDREN);start=time.monotonic_ns();reason=None
        with (work/(stage+".log")).open("w") as out,(work/(stage+".stderr")).open("w") as err:
            process=subprocess.Popen(command,cwd=work,stdout=out,stderr=err,preexec_fn=child_limits)
            while True:
                try:code=process.wait(timeout=min(5,max(0.1,remaining)))
                except subprocess.TimeoutExpired:
                    remaining=deadline-time.time()
                    size=sum(p.stat().st_size for p in work.rglob("*") if p.is_file())
                    if remaining<=0 or size>limits["task_data_bytes"]:
                        reason="overall elapsed ceiling" if remaining<=0 else "task-data ceiling"
                        process.kill();code=process.wait();break
                    continue
                break
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        receipt={"stage":stage,"exit_code":code,"resource_stop":reason,"elapsed_nanoseconds":time.monotonic_ns()-start,
                 "reported_user_seconds":repr(after.ru_utime-before.ru_utime),
                 "reported_system_seconds":repr(after.ru_stime-before.ru_stime),"children_peak_resident_kib":after.ru_maxrss}
        measurements.append(receipt);(work/(stage+"-resource.json")).write_text(json.dumps(receipt,indent=2)+"\n")
        print(json.dumps(receipt),flush=True)
        assert code==0,(stage,reason,(work/(stage+".stderr")).read_text()[-2000:])

    def completed(label,stage):
        for prefix in ("resume-",""):
            path=work/(prefix+label+"-"+stage+"-resource.json")
            if path.exists() and json.loads(path.read_text())["exit_code"]==0:return True
        return False

    def compress_completed(label):
        receipt_path=work/("resume-"+label+"-compression.json")
        previous=json.loads(receipt_path.read_text()) if receipt_path.exists() else {"files":{}}
        start=time.monotonic_ns()
        paths=sorted((work/label).glob("candidate-*.txt"))+sorted((work/label).glob("transfer-*.txt"))
        for path in paths:
            assert time.time()<deadline,"original overall elapsed ceiling reached during lossless compression"
            digest=file_hash(path);size=path.stat().st_size;destination=path.with_suffix(path.suffix+".gz")
            with path.open("rb") as source,destination.open("wb") as raw:
                with gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0,compresslevel=1) as target:
                    while chunk:=source.read(1<<20):target.write(chunk)
            check=sha256()
            with gzip.open(destination,"rb") as stream:
                while chunk:=stream.read(1<<20):check.update(chunk)
            assert check.hexdigest()==digest
            previous["files"][path.name]={"uncompressed_sha256":digest,"uncompressed_bytes":size,
                                          "compressed_sha256":file_hash(destination),"compressed_bytes":destination.stat().st_size}
            path.unlink()
        previous["last_elapsed_nanoseconds"]=time.monotonic_ns()-start
        receipt_path.write_text(json.dumps(previous,indent=2)+"\n")

    run("resume-compile-mark",["g++","-std=c++17","-O3",str(HERE/"ten_type_mark_bounded.cpp"),"-lgmpxx","-lgmp","-o","ten-type-mark-bounded"])
    for label,count in TYPES.items():
        arguments=[*label,str(count),label]
        for stage in ("generate","select","kernel","assemble"):
            if completed(label,stage):continue
            if stage=="kernel":command=[sys.executable,"-B",str(HERE/"ten_type_kernel.py"),str(work/label)]
            else:command=[str(work/"ten-type-scalar"),stage,*arguments]
            run("resume-"+label+"-"+stage,command)
        if not completed(label,"mark"):
            path=work/label/"marked.txt"
            if path.exists():path.rename(path.with_name("marked-incomplete-original.txt"))
            run("resume-"+label+"-mark",[str(work/"ten-type-mark-bounded"),*label,str(count),str(min(batch,count)),
                                       str(work/label/"scalar.txt"),str(path)])
        compress_completed(label)
    receipt={"producer_passed":True,"complete_ten_types":True,"original_variables":1117,
             "complete_scalar_copies":525,"measurements":measurements,"overall_deadline_utc":registration["overall_deadline_utc"],
             "scope":"Complete native scalar and marked-factor producer only. Independent full native checks and the coupled rank/kernel remain necessary.","score_credit":0}
    (work/"resume-result.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":main()
