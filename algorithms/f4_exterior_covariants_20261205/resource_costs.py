"""Audit the two native F4 projections, restart, independent evaluations and process costs."""
import argparse
from decimal import Decimal
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re

from replay_fibre import DATA, HERE, mathematical_digest, steps


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix==".gz" else data)


def review_key(label):
    _,component,kind_family = label.split("-",2)
    if kind_family.startswith("middle-"):
        return int(component), "middle", kind_family.removeprefix("middle-")
    kind,family = kind_family.split("-",1)
    return int(component),family,kind


def collect(folder, transcripts):
    serial_path = folder/"costs.json"
    receipt = read(folder/"resource-result.json")
    if mathematical_digest(serial_path)!=receipt["costs_sha256"]:
        raise ArithmeticError("The completed replay has a different cost inventory")
    products = {}
    for key,file,reference in (
            ("direct","direct.json","integral/review-fibre.json"),
            ("decomposition","product-decomposition.json.gz","integral/product-decomposition.json.gz")):
        value = read(folder/file)
        if value!=read(DATA/reference):
            raise ArithmeticError("The complete rational solution differs from its reference")
        products[key] = value
    stages = dict(steps(folder))
    checked = {label:read(args[-1]) for label,args in stages.items()
               if label.startswith(("review-0-","review-1-"))}
    extra = sorted((folder/"parallel-reviews").glob("*/cost.json"))
    failed = sorted(folder.glob("*-failure.json")) + sorted((folder/"parallel-reviews").glob("*/failure-*.json"))
    if list((folder/"parallel-reviews").glob("*/mismatch-*.json")):
        raise ArithmeticError("An independent evaluation differs from the original")
    return dict(source_directory=str(HERE),scratch_directory=str(folder),serial=read(serial_path),
                parallel=[read(f) for f in extra],failed=[read(f) for f in failed],result=receipt,
                projections=checked,products=products,outer={f.stem:f.read_text() for f in transcripts})


def verify(packet):
    source,scratch = packet["source_directory"],packet["scratch_directory"]
    def portable(args):
        return [str(s).replace(scratch,"SCRATCH").replace(source,"SOURCE").replace(str(HERE),"SOURCE") for s in args]
    model = dict(steps(Path("SCRATCH")))
    model = {label:portable(args) for label,args in model.items()}
    serial = packet["serial"]
    if list(model)!=[t["stage"] for t in serial] or len(serial)!=packet["result"]["stages"]:
        raise ArithmeticError("Incomplete native construction or independent verification")
    original_bytes = (json.dumps(serial,indent=2)+"\n").encode()
    if sha256(original_bytes).hexdigest()!=packet["result"]["costs_sha256"]:
        raise ArithmeticError("The archived wait4 records were altered")
    review = [read(DATA/"rational/native-review.json"),read(DATA/"integral/native-review.json")]
    keys = {label for label in model if label.startswith(("review-0-","review-1-"))}
    if set(packet["projections"])!=keys:
        raise ArithmeticError("The independent coordinate passes are incomplete")
    for label in keys:
        component,family,kind = review_key(label)
        archive = review[component]["receipts"]
        expected = archive["middle"][kind] if family=="middle" else archive["predecessors"][family][kind]
        if packet["projections"][label]!=expected:
            raise ArithmeticError("A reconstructed coordinate packet differs")
    direct=read(DATA/"integral/review-fibre.json")
    if (packet["products"]["decomposition"]!=read(DATA/"integral/product-decomposition.json.gz")
            or packet["products"]["direct"]!=direct or packet["result"]["direct"]!=direct):
        raise ArithmeticError("Final affine and homogeneous checks differ")
    total_child_us = 0
    for group in ("serial","parallel","failed"):
        for row in packet[group]:
            label = row["stage"]
            command = portable(row["command"][2:])
            expected = model[label].copy()
            if group=="parallel":
                expected[0] = "SOURCE/"+expected[0]
                expected[-1] = "SCRATCH/parallel-reviews/"+label+"/"+Path(expected[-1]).name
                native = packet["projections"][label]
                checkpoint = (json.dumps(native)+"\n").encode()
                if row["certificate_sha256"]!=sha256(checkpoint).hexdigest():
                    raise ArithmeticError("Parallel checkpoint digest changed")
            script = HERE/Path(command[0]).name
            if (command!=expected or row["command"][1]!="-B"
                    or sha256(script.read_bytes()).hexdigest()!=row["script_sha256"]
                    or (row["exit"]==0)!=(group!="failed")):
                raise ArithmeticError(("Timed invocation differs from its declared stage",label))
            if row["peak_rss_bytes"]<=0 or min(row["user_seconds"],row["system_seconds"],row["elapsed_seconds"])<0:
                raise ArithmeticError("Invalid child resource counter")
            total_child_us += round(Decimal(str(row["user_seconds"]))*10**6)
            total_child_us += round(Decimal(str(row["system_seconds"]))*10**6)
    wrappers = packet["outer"]
    if set(wrappers)!={"f4-resource-fresh","f4-resource-resumed","f4-parallel-reviews"}:
        raise ArithmeticError("The failed, resumed and parallel parent commands must all be counted")
    cpu = Decimal(0)
    peak = 0
    for raw in wrappers.values():
        def field(pattern):
            found = re.findall(pattern,raw,re.MULTILINE)
            if len(found)!=1:
                raise ArithmeticError("Incomplete outer process accounting")
            return found[0]
        cpu += sum(Decimal(field("^"+k+r" (\d+\.\d+)\s*$")) for k in ("user","sys"))
        peak = max(peak,int(field(r"^\s*(\d+)\s+maximum resident set size\s*$")))
    if cpu+Decimal("0.06")<Decimal(total_child_us)/10**6 or peak!=max(
            r["peak_rss_bytes"] for g in ("serial","parallel","failed") for r in packet[g]):
        raise ArithmeticError("Child and parent counters disagree")
    return dict(successful_serial=len(serial),additional_parallel=len(packet["parallel"]),
                failed_attempts=len(packet["failed"]),charged_cpu_seconds=str(cpu),
                child_cpu_microseconds=total_child_us,largest_process_rss_bytes=peak,
                independent_projection_passes=len(keys),original_variables=direct["source_coefficients"],
                native_zero_residuals=[direct[k] for k in ("first_integral_zero_coordinates",
                                       "second_integral_zero_coordinates","original_mod_1009_zero_coordinates")])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="task",required=True)
    c=sub.add_parser("collect")
    c.add_argument("folder",type=Path)
    c.add_argument("--outer",type=Path,nargs=3,required=True)
    for cmd in (c, sub.add_parser("verify")):
        cmd.add_argument("packet",type=Path)
    a=p.parse_args()
    packet=collect(a.folder.resolve(),a.outer) if a.task=="collect" else read(a.packet)
    result=verify(packet)
    if a.task=="collect":
        packet["totals"]=result
        a.packet.write_bytes(gzip.compress((json.dumps(packet,separators=(",",":"))+"\n").encode(),mtime=0))
    elif result!=packet["totals"]:
        raise ArithmeticError("Published F4 totals differ")
    print(json.dumps(result,indent=2))
