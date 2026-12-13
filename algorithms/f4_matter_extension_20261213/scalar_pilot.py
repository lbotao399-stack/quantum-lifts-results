"""Reproduce and package the complete two-copy F4 scalar pilot.

The default reconstructs every native input and candidate. Use
--package-existing only for outputs of a completed recorded local run.
The independent check is a separate command, scalar_pilot_review.py.
"""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
import subprocess
import sys
from time import monotonic_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def digest(data):
    return sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--package-existing",action="store_true")
    parser.add_argument("--output",type=Path,default=HERE / "data/scalar-pilot-0008.json.gz")
    parser.add_argument("--receipt",type=Path,default=HERE / "scalar-pilot-build.json")
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True,exist_ok=True)
    commands = [
        ("native",[sys.executable,"-B",str(ROOT / "algorithms/f4_seventh_extension_20261212/prepare.py")]),
        ("compile",["g++","-std=c++17","-O3",str(HERE / "scalar_pilot.cpp"),"-lgmpxx","-lgmp",
                    "-o",str(work / "scalar-pilot")]),
        ("run",[str(work / "scalar-pilot"),"0","0","0","8","2","pilot"]),
    ]
    measurements = []
    if args.package_existing:
        measurements = [json.loads((work / "run-resource.json").read_text())]
        assert measurements[0]["exit_code"]==0
    else:
        for stage,command in commands:
            before = resource.getrusage(resource.RUSAGE_CHILDREN)
            started = monotonic_ns()
            with (work / (stage+".log")).open("w") as output, (work / (stage+".stderr")).open("w") as errors:
                result = subprocess.run(command,cwd=work,stdout=output,stderr=errors)
            after = resource.getrusage(resource.RUSAGE_CHILDREN)
            measurements.append({"stage":stage,"exit_code":result.returncode,
                                 "elapsed_nanoseconds":monotonic_ns()-started,
                                 "reported_user_seconds":repr(after.ru_utime-before.ru_utime),
                                 "reported_system_seconds":repr(after.ru_stime-before.ru_stime),
                                 "peak_resident_kib":after.ru_maxrss})
            print(json.dumps(measurements[-1]),flush=True)
            assert result.returncode==0,(stage,(work / (stage+".stderr")).read_text()[-3000:])
    names = ["pilot-scalar.txt","pilot-summary.txt"] + [
        "pilot-marked-"+label+".txt" for label in ("0008","0016","0017","0106","1006","1008")]
    files = {name:(work / name).read_text() for name in names}
    assert files["pilot-scalar.txt"].splitlines()[0]=="2"
    assert files["pilot-marked-1006.txt"].splitlines()[0]=="2 1 60235"
    payload = gzip.compress(json.dumps(files,sort_keys=True,separators=(",",":")).encode(),mtime=0)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_bytes(payload)
    sources = [HERE / "scalar_pilot.cpp",HERE / "scalar_pilot.py"] + [
        ROOT / "algorithms/f4_seventh_extension_20261212" / name
        for name in ("core.h","big.h","exactscalar.h","prepare.py","native.b64")]
    receipt = {"producer_passed":True,"mode":"package_existing" if args.package_existing else "fresh_rebuild",
               "input_weight":[0,0,0,8],"scalar_copies":2,"ghost_copies":1,
               "native_input_sha256":{name:digest((work/name).read_bytes()) for name in ("colour.dat","extra.dat")},
               "source_sha256":{str(path.relative_to(ROOT)):digest(path.read_bytes()) for path in sources},
               "candidate_sha256":{name:digest(value.encode()) for name,value in files.items()},
               "archive_sha256":digest(payload),"compressed_bytes":len(payload),
               "measurements":measurements,"summary":files["pilot-summary.txt"].splitlines(),
               "scope":"Complete two-copy scalar candidates and all native adjoint-coupled marked scalar factors. Full global cross-type equations remain.",
               "score_credit":0}
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({"archive_sha256":receipt["archive_sha256"],"compressed_bytes":len(payload)}),flush=True)


if __name__=="__main__":
    main()
