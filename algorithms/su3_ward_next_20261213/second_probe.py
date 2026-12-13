"""Full exact second reverse-Ward test via faithful colour-tensor evaluation.

All outputs of each selected native input are retained. The six universal
five-leg probes in UNIVERSAL_COLOUR.md use just three input triples, all
off-diagonal basis units. Lowering each input index with the native metric
therefore gives exactly one native coordinate per input. The analogous
three-leg triangle probe (0,2,6) uses one input pair. Since we test the
entire output polynomial, all output polarizations of those probes vanish
if and only if the required probe values vanish. No projector is used.
"""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import sys
from tempfile import TemporaryDirectory
from time import monotonic_ns, process_time_ns

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "algorithms/su3_second_reverse_ward_20261207"))
from second_reverse_ward import INPUTS, Operators, digest

TREE_PROBES = ((0,0,2,2,6), (0,0,2,3,4), (0,0,2,6,2),
               (0,1,2,2,5), (0,2,0,2,6), (0,2,0,3,4))
LOOP_PROBE = (0,2,6)
EXPECTED = {
    5:(1,4,64,1984,1,12),
    6:(5,32,320,16128,5,93),
    7:(12,140,768,71040,12,412),
    8:(26,432,1664,219904,26,1284),
    9:(45,1089,2880,555328,45,3242),
    10:(75,2372,4800,1210880,75,7072),
    11:(112,4662,7168,2381568,112,13930),
    12:(164,8454,10496,4320768,164,25275),
}

def timeout(*_):
    raise TimeoutError("registered elapsed cap reached")

def serialize_terms(terms):
    return [[{"word": w, "coefficient": str(v)} for w,v in sorted(part.items())] for part in terms]

def native_assignments(op, probes, arity):
    inputs = set()
    for probe in probes:
        for cs in product(*(range(8) for _ in range(arity))):
            weights = [op.colour.metric[x][c] for x,c in zip(probe[:arity],cs)]
            if all(weights):
                # Every probe uses off-diagonal input basis units, so this
                # contraction is a single coordinate, with coefficient one.
                assert all(w == 1 for w in weights)
                inputs.add(cs)
    return sorted(inputs)

def run(args):
    if hasattr(os, "sched_getaffinity"):
        os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
    signal.signal(signal.SIGALRM, timeout)
    signal.alarm(args.seconds)
    t0,c0 = monotonic_ns(),process_time_ns()
    counts = Counter()
    checksum = sha256()
    receipt = {"degree":args.degree,"mode":args.mode,"counts":counts,
               "status":"incomplete","projection_constructed":False,
               "native_input_sha256":INPUTS,"score_change":0}
    try:
      with TemporaryDirectory(prefix="su3-ward-full-") as tmp:
        prod = Path(tmp)
        old = prod / "algorithms/su3_j30_classical_ranks/bmn_return/reverse_ward.py"
        old.parent.mkdir(parents=True)
        shutil.copyfile(ROOT/"algorithms/su3_to80_20261213/inputs/reverse_ward.py",old)
        runtime = "algorithms/su3_independent_prime_20261118"
        (prod/runtime).symlink_to(ROOT/runtime,target_is_directory=True)
        op = Operators(prod)
        packet = ROOT/'algorithms/su_full_jet_census_20261206/data/ward-separation-degree12.json'
        record = json.loads(packet.read_bytes())
        assert (record['degree'],record['spin'],record['flavour']) == (12,0,1)
        op.first = op.old.decode(record['coefficients'])
        receipt['first_packet_sha256'] = digest(packet)
        assignments = {2:native_assignments(op,(LOOP_PROBE,),2),
                       3:native_assignments(op,TREE_PROBES,3)}
        assert assignments == {2:[(2,0)],3:[(2,0,2),(2,2,0),(2,4,0)]}
        receipt["native_probe_inputs"] = assignments
        letters = op.old.letters(args.degree)
        for length in (2,3):
          for labels in combinations_with_replacement(letters,length):
            if sum(map(op.old.letter_degree,labels)) != args.degree:
                continue
            if any(sum(i in l[2] for l in labels) < (1 if i==1 else 2) for i in range(3)):
                continue
            counts[f"multisets_{length}"] += 1
            # Count every native assignment independently of the probes.
            multiplicity = Counter(l for l in labels if op.old.is_ferm(l))
            from math import prod as multiply, perm
            counts[f"full_inputs_{length}"] += 8**(length-sum(multiplicity.values()))*multiply(perm(8,m) for m in multiplicity.values())
            colour_list = product(range(8),repeat=length) if args.mode=="full" else assignments[length]
            for cs in colour_list:
                w = tuple(zip(labels,cs))
                if not op.old.canonical(w)[0]:
                    continue
                residual,terms = op.defect(w)
                counts[f"tested_inputs_{length}"] += 1
                counts["equations"] += len(set().union(*(p.keys() for p in terms)))
                for i,p in enumerate(terms):
                    counts[f"composite_{i}"] += len(p)
                checksum.update(repr((w,tuple(tuple((z,str(c)) for z,c in sorted(p.items())) for p in terms))).encode())
                if residual:
                    receipt["status"]="nonzero_native_defect"
                    receipt["defect_input"]=w
                    receipt["residual_and_four_composites"]=serialize_terms([residual,*terms])
                    return receipt
            op.clear_coordinate_caches()
            if (counts["multisets_2"]+counts["multisets_3"])%100 == 0:
                print(json.dumps(dict(counts)),flush=True)
        got=tuple(counts[x] for x in ("multisets_2","multisets_3","full_inputs_2","full_inputs_3","tested_inputs_2","tested_inputs_3"))
        e=EXPECTED[args.degree]
        assert got == (e if args.mode=="probe" else e[:4]+e[2:4]),(got,e)
        receipt["status"]="complete_zero"
    except Exception as exc:
        receipt["error"]=repr(exc)
    finally:
        signal.alarm(0)
        receipt["composite_coefficient_sha256"]=checksum.hexdigest()
        receipt["resources"]={"cpu_count":1,"elapsed_cap_seconds":args.seconds,
          "wall_ns":monotonic_ns()-t0,"cpu_ns":process_time_ns()-c0,
          "peak_rss_bytes":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024}
        receipt["operator_sha256"]=digest(ROOT/"algorithms/su3_second_reverse_ward_20261207/second_reverse_ward.py")
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(receipt,indent=2)+"\n")
        print(json.dumps({k:v for k,v in receipt.items() if k!="residual_and_four_composites"}),flush=True)
    return receipt

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degree",type=int,choices=EXPECTED,required=True)
    p.add_argument("--mode",choices=("probe","full"),default="probe")
    p.add_argument("--seconds",type=int,default=1800)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if not 0<a.seconds<=1800:
        p.error("registered cap is 1800 seconds")
    r=run(a)
    if r["status"]!="complete_zero":
        raise SystemExit(1)
