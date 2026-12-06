"""Replay the two registered blocks, interrupt and resume them, and reject corrupted certificates."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import shutil
import signal
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from pipeline import encoded, frame, save
from review import review


HERE = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def compare_published(folder, archive):
    """Compare mathematical inputs and outputs without depending on the gzip container."""
    checkpoints = {p.name for p in folder.glob("*.json.gz")}
    with ZipFile(archive) as stored:
        names = stored.namelist()
        if len(names) != len(set(names)) or set(names) != checkpoints | {"result.json", "interruption.json"}:
            raise ArithmeticError("Published certificate has a different inventory")
        for name in sorted(checkpoints | {"result.json"}):
            observed = (folder / name).read_bytes()
            expected = stored.read(name)
            if name.endswith(".gz"):
                observed, expected = gzip.decompress(observed), gzip.decompress(expected)
            if observed != expected:
                raise ArithmeticError("Published calculation differs at " + name)


def reject(check, error):
    try:
        check()
    except (ArithmeticError,ValueError) as exc:
        if error not in str(exc):
            raise
        return str(exc)
    raise ArithmeticError("A corrupted certificate was accepted")


def corruptions(original, scratch, repository):
    from review import load_data

    with TemporaryDirectory(dir=scratch) as tmp:
        path = Path(tmp)/"trial"
        shutil.copytree(original,path)
        name = next(f.name for f in sorted(path.glob("Q1-*.json.gz"))
                    if load_data(f)["finite"]["entries"])
        file = path/name
        initial = file.read_bytes()
        obj = json.loads(gzip.decompress(initial))
        row = obj["body"]["data"]["finite"]["entries"][0]
        from fractions import Fraction
        row[2] = str(Fraction(row[2])+1)
        save(file,gzip.compress(encoded(obj),mtime=0))
        integrity = reject(lambda:load_data(file),"Corrupt checkpoint")
        obj["sha256"] = sha256(encoded(obj["body"])).hexdigest()
        save(file,gzip.compress(encoded(obj),mtime=0))
        action = reject(lambda:review(path,repository),"Independent trace operation disagrees")
        save(file,initial)
        result = json.loads((path/"result.json").read_bytes())
        result["pages"][-1]["spaces"].pop()
        save(path/"result.json",encoded(result))
        missing = reject(lambda:review(path,repository),"Incomplete filtered space inventory")
        result = json.loads((original/"result.json").read_bytes())
        block = next(r for r in result["cochains"] if r["stable_image"])
        block["stable_image"] -= 1
        block["fortuitous_quotient"] += 1
        save(path/"result.json",encoded(result))
        stable = reject(lambda:review(path,repository),"Stable-cycle image or finite-rank quotient differs")
    return {"digest":integrity,"native_quantum_coefficient":action,"missing_space":missing,"fortuity":stable}


def replay(repository,scratch):
    frame(repository)
    tasks = json.loads((HERE/"REGISTER.json").read_bytes())["tasks"]
    reports = []
    for task in tasks:
        n = int(task["group"][3:-1])
        folder = scratch/f"su{n}-native"
        folder.mkdir(parents=True,exist_ok=True)
        command = [sys.executable,"-B",str(HERE/"pipeline.py"),"--repository",str(repository),
                   "--group",task["group"],"--charge",*map(str,task["charges"])]
        args = [*command,"--out",str(folder)]
        receipt = folder/"interruption.json"
        if not receipt.exists():
            if any(folder.glob("cochains-*.json.gz")):
                raise ValueError("Use a fresh directory for the deliberate interruption")
            with subprocess.Popen(args,stdout=subprocess.PIPE,text=True) as job:
                for line in job.stdout:
                    if line.strip()=="cochains-0-2":
                        job.send_signal(signal.SIGTERM)
                        break
                status = job.wait()
            if status != -signal.SIGTERM:
                raise RuntimeError("The requested interruption did not occur")
            points = {f.name:digest(f) for f in sorted(folder.glob("cochains-*.json.gz"))}
            if not points: raise ArithmeticError("No completed checkpoint survived")
            save(receipt,encoded({"exit":status,"checkpoints":points}))
        interrupted = json.loads(receipt.read_bytes())
        if interrupted["exit"]!=-signal.SIGTERM:
            raise ValueError("Invalid interruption receipt")
        subprocess.run(args,check=True)
        if any(digest(folder/k)!=v for k,v in interrupted["checkpoints"].items()):
            raise ArithmeticError("A completed stage changed on restart")
        other = scratch/f"su{n}-trace"
        subprocess.run([*command,"--implementation","trace","--out",str(other)],check=True)
        if digest(folder/"result.json")!=digest(other/"result.json"):
            raise ArithmeticError("The independent trace action gives a different cohomology")
        verified = review(folder,repository)
        compare_published(folder,HERE/"data"/f"su{n}.zip")
        report={"group":task["group"],"charge":task["charges"],"interrupted":interrupted,
                "native_result_sha256":digest(folder/"result.json"),"trace_result_sha256":digest(other/"result.json"),
                "independent":verified,"rejected_corruptions":corruptions(folder,scratch,repository)}
        save(scratch/f"su{n}-review.json",encoded(report))
        reports.append(report)
    return reports


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--scratch",type=Path,required=True)
    args=p.parse_args()
    args.scratch.mkdir(parents=True,exist_ok=True)
    reports=replay(args.repository.resolve(),args.scratch.resolve())
    for r in reports:
        print(r["group"],r["independent"]["pages"],len(r["rejected_corruptions"]),flush=True)
