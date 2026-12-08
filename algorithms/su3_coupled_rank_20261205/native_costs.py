"""Account for the native SU(3) production solve from pinned recipes through original residuals."""
import argparse
from collections import Counter
from decimal import Decimal
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re


def files():
    yield "compilation", "su3-fresh-build", (), "build_native.py"
    yield "compilation", "su3-circuit-compile", (), "trace_circuit.cpp"
    for method in ("native","trace"):
        yield "source", "su3-fresh-source-"+method, (), "quantum_source_replay.py"
    for order,target in ((1,9),(1,12),(2,31)):
        yield "source", f"su3-crt-{order}-{target}", (order,target), "integer_rhs.py"
    yield "source", "su3-native-rhs-audit", (), "check_integer_rhs.py"
    for order,targets in ((1,(0,1,3,5,8)),(2,(2,4,12,13,17,18,28,29,30,31,35,36))):
        for t in targets:
            yield "native maps", f"su3-native-direct-{order}-{t}", (order,t), "first_native.py"
    for t in (2,4,6,7,9,10,11,12):
        yield "native maps", f"su3-native-first-{t}", (1,t), "first_native.py"
    for tag,targets in (("native-second",(0,1,3,8,9,11,15,16,20,21,24,25,26,32,33,34)),
                        ("additional-second",(34,24,14,7)),("prerequisite",(10,27)),
                        ("final-second",(19,5)),("early-second",(23,22))):
        for t in targets:
            yield "native maps", f"su3-{tag}-{t}", (2,t), "first_native.py"
    yield "native maps", "su3-restored-second-06", (2,6), "first_native.py"
    for t,name in ((18,"controls"),(7,"last"),(19,"last"),(5,"first"),(22,"full")):
        yield "native maps", f"circuit-{t}-{name}", (2,t), "circuit_rows.py"
    yield "independent verification", "su3-complete-circuit-check", (), "check_circuit.py"
    for method in ("recovered","discovered"):
        yield "native prefix replay", "su3-all-native-"+method, (), "native_stages.py"
    for tag,endpoints in (("stages",("nine","ten",11,12,13,21,25,29,33,37,40,44,47,50)),
                          ("discovery",(11,13,33,37,40,44,47,50)),
                          ("threshold-stage",(38,39,40,41))):
        for n in endpoints:
            yield "elimination", f"su3-{tag}-{n}", (), "native_stages.py"
    for tag in ("threshold-recovered","extra-42-recovered","extra-42-discovered","native-45","discovered-45"):
        yield "elimination", "su3-"+tag, (), "native_stages.py"
    for n in (13,33,37,40,42,44,45,47,50):
        yield "independent verification", f"su3-independent-{n}", (), "check_native_stages.py"
    for n in (13,37,50):
        yield "source response", f"su3-response-{n}", (), "source_response.py"
    for n in (38,39,40,41):
        yield "source response", f"su3-threshold-response-{n}", (), "source_response.py"
    for n in (13,37,41,50):
        yield "dual certificates", f"su3-source-separators-{n}", (), "source_separators.py"
        yield "independent verification", f"su3-response-direct-{n}", (), "check_source_response.py"


def read(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def measures(raw):
    def quantity(pattern):
        m = re.findall(pattern,raw,re.MULTILINE)
        if len(m)!=1:
            raise ValueError("Incomplete Darwin time -lp receipt")
        return m[0]
    elapsed, user, system = [quantity("^"+k+r" (\d+\.\d+)\s*$") for k in ("real","user","sys")]
    peak = int(quantity(r"^\s*(\d+)\s+maximum resident set size\s*$"))
    return str(Decimal(user)+Decimal(system)),peak,elapsed


def verify(packet, repository):
    original = repository/"data/N4_SU3_j30_independent_residuals_20261118.json"
    if sha256(original.read_bytes()).hexdigest()!=packet["original_receipt_sha256"]:
        raise ValueError("Original production incidence changed")
    ref = {(v["equation"],v["target"]):v for v in read(original)["targets"]}
    runs = packet["runs"]
    if len({r["name"] for r in runs})!=len(runs) or len(runs)!=len(list(files())):
        raise ValueError("Missing or duplicated timed invocation")
    times, coverage, seen = Counter(), set(), set()
    peak = 0
    for r,(group,name,charge,method) in zip(runs,files(),strict=True):
        if (r["group"],r["name"],tuple(r["target"]),r["program"])!=(group,name,charge,method):
            raise ValueError("The measured work differs from the phase inventory")
        raw = r["time_lp"]
        if sha256(raw.encode()).hexdigest()!=r["time_sha256"]:
            raise ValueError("Altered time transcript")
        total,rss,_ = measures(raw)
        times[group] += Decimal(total)
        peak = max(peak,rss)
        if method=="first_native.py" and "terminated abnormally" not in raw and "Traceback" not in raw:
            coverage.add(charge)
    if coverage != set(ref):
        raise ValueError("Construction costs omit one or more native targets")
    if len(packet["native_targets"]) != len(ref):
        raise ValueError("Incomplete native target inventory")
    blocks = entries = 0
    for row in packet["native_targets"]:
        key = tuple(row["target"])
        expected = ref[key]
        matrices = [[kind,i,n,width,h] for kind,i,t,n,width,h in expected["matrices"] if t==key[1]]
        if key in seen or sorted(matrices) != sorted(row["matrices"]):
            raise ValueError("An assembled source, incidence, size or original digest differs")
        seen.add(key)
        blocks += len(matrices)
        entries += sum(n*k for _,_,n,k,_ in matrices)
    if seen!=coverage:
        raise ValueError("The cost and native output inventories differ")
    direct = packet["direct"]
    if (len(seen),blocks,entries,4*sum(t["coordinates"] for t in ref.values()))!=(
            direct["stages"],direct["original_matrices"],direct["original_matrix_entries"],direct["zero_solution_residuals"]):
        raise ValueError("Original-coordinate verification does not cover construction")
    response = packet["source_response"]
    if (response["original_matrices"],response["original_matrix_entries"],response["native_variables"],
            response["verified_primal_entries"],response["verified_dual_zero_entries"],
            response["rank_of_source_obstructions"]) != (blocks,entries,direct["variables"],
                    direct["zero_solution_residuals"],3*direct["variables"],2):
        raise ValueError("The independent original-source and dual certificates do not cover the solve")
    return dict(timed_invocations=len(runs),sources_and_targets=blocks,original_coefficients=entries,
                cpu_seconds_by_phase={k:str(v) for k,v in times.items()},
                charged_cpu_seconds=str(sum(times.values())),largest_process_rss_bytes=peak)


def collect(work, repository):
    original = repository/"data/N4_SU3_j30_independent_residuals_20261118.json"
    targets = []
    for t in read(original)["targets"]:
        order,index = t["equation"],t["target"]
        folder = ("target-" if order==1 else "second-target-")+f"{index:02}"
        result = read(work/"su3-native-p1000033.nosync"/folder/"result.json")
        if (result["order"],result["target"],result["prime"]) != (order,index,1000033):
            raise ValueError("Wrong native action file")
        targets.append(dict(target=[order,index],matrices=[
            [m.get("kind","first"),m["source"],m["rows"],m["width"],m["npy_sha256"]]
            for m in result["matrices"]]))
    for method,directory in (("recovered","su3-native-stages.nosync"),("discovered","su3-discovered-stages.nosync")):
        fresh = read(work/("su3-all-native-"+method+".nosync")/"prefix-33.json")
        earlier = read(work/directory/"prefix-50.json")
        # The original eleven recovered receipts precede the explicit method
        # field. Those receipts were written by the archive-gauge solver only.
        initial_stages = [dict(stage) for stage in earlier["stages"][:33]]
        if method == "recovered":
            for stage in initial_stages[:11]:
                stage.setdefault("method","archive-gauge")
        if fresh["stages"]!=initial_stages:
            raise ArithmeticError("Fresh native-only checkpoint differs before continuation")
    runs = []
    for group,name,target,program in files():
        path=work/(name+".time")
        raw=path.read_bytes()
        runs.append(dict(group=group,name=name,program=program,target=target,
                         time_lp=raw.decode(),time_sha256=sha256(raw).hexdigest()))
    return dict(platform="Darwin, arm64, Mac16,7, Apple M4 Pro, 25769803776 bytes installed memory",
                original_receipt_sha256=sha256(original.read_bytes()).hexdigest(),native_targets=targets,
                direct=read(work/"su3-independent-50.json"),
                source_response=read(work/"su3-response-direct-50.json"),runs=runs)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--collect",type=Path)
    source.add_argument("--packet",type=Path)
    parser.add_argument("--write",type=Path)
    a=parser.parse_args()
    if a.collect and not a.write:
        parser.error("A collected run needs an output packet")
    packet=collect(a.collect,a.repository) if a.collect else read(a.packet)
    summary=verify(packet,a.repository)
    if a.collect:
        packet["costs"]=summary
        raw=(json.dumps(packet,separators=(",",":"))+"\n").encode()
        a.write.write_bytes(gzip.compress(raw,mtime=0) if a.write.suffix==".gz" else raw)
    elif packet["costs"]!=summary:
        raise ArithmeticError("Published cost totals differ")
    print(json.dumps(summary,indent=2))
