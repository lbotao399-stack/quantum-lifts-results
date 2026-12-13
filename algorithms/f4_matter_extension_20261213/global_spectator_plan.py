"""Reproduce exact full-domain character sizes and incidence planning.

The output contains no claimed rank of a native differential and no
prediction that the global extension is soluble.
"""
import argparse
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
TEN={"0006":(2108,296),"0008":(67,11),"0015":(1697,496),"0024":(903,391),
     "0104":(4265,1276),"1014":(2389,1063),"1015":(365,181),"1104":(1037,482),
     "2004":(3650,979),"2006":(95,33)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE/"global-spectator-plan.json")
    args=parser.parse_args();work=args.work.resolve();work.mkdir(parents=True,exist_ok=True)
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))});resource.setrlimit(resource.RLIMIT_AS,(12884901888,)*2)
    inputs=HERE/"review-receipt.json";records=json.loads(inputs.read_text())["records"]
    (work/"global-planning-input.txt").write_text(str(len(records))+"\n"+"\n".join(
        " ".join(map(str,row["weight"]+[row["scalar_copies"],row["ghost_columns"]])) for row in records)+"\n")
    stages=[]
    commands=[("native",[sys.executable,"-B",str(ROOT/"algorithms/f4_seventh_extension_20261212/prepare.py")]),
              ("compile",["g++","-std=c++17","-O3",str(HERE/"global_spectator_plan.cpp"),"-lgmpxx","-lgmp","-o","global-spectator-plan"]),
              ("plan",["./global-spectator-plan","global-planning-input.txt"])]
    for name,command in commands:
        start=monotonic_ns();before=resource.getrusage(resource.RUSAGE_CHILDREN)
        with (work/(name+".stdout")).open("w") as output,(work/(name+".stderr")).open("w") as error:
            result=subprocess.run(command,cwd=work,stdout=output,stderr=error,timeout=60)
        after=resource.getrusage(resource.RUSAGE_CHILDREN)
        stages.append({"stage":name,"exit_code":result.returncode,"elapsed_nanoseconds":monotonic_ns()-start,
                       "reported_user_seconds":repr(after.ru_utime-before.ru_utime),"reported_system_seconds":repr(after.ru_stime-before.ru_stime),
                       "children_peak_resident_kib":after.ru_maxrss})
        assert result.returncode==0,(name,(work/(name+".stderr")).read_text())
    inputs,outputs=[],[]
    for line in (work/"plan.stdout").read_text().splitlines():
        fields=line.split()
        if fields[0]=="input":
            row={"weight":list(map(int,fields[1])),"scalar_copies":int(fields[2]),"ghost_copies":int(fields[3]),
                 "raw_cube_seeds":int(fields[4]),"complete_coupled_highest_columns":int(fields[5]),
                 "largest_cube_weight_space":int(fields[6]),"spectator_types_used":int(fields[7]),
                 "largest_cube_coupling":int(fields[8])}
            if fields[1] in TEN:assert (row["raw_cube_seeds"],row["complete_coupled_highest_columns"])==TEN[fields[1]]
            inputs.append(row)
        elif fields[0]=="output":
            outputs.append({"weight":list(map(int,fields[1])),"input_types":int(fields[2]),
                "adjoint_coupling_multiplicities":int(fields[3]),"scalar_factor_columns":int(fields[4]),
                "original_input_variables":int(fields[5]),"complete_spectator_coordinate_capacity":int(fields[6]),
                "complete_exterior_four_weight_space":int(fields[7])})
    active=[row for row in inputs if row["ghost_copies"]]
    feasible=[row for row in outputs if row["complete_exterior_four_weight_space"]]
    assert len(inputs)==190 and len(active)==97 and len(outputs)==190 and len(feasible)==97
    assert sum(row["scalar_copies"]*row["ghost_copies"] for row in inputs)==30112
    receipt={"planning_passed":True,"method":"Exact1152-term Weyl character alternant for S_(222) tensor exterior cube, plus complete adjoint highest presentations and literal exterior weight counts.",
             "all_scalar_types":190,"all_scalar_copies":sum(row["scalar_copies"] for row in inputs),
             "all_raw_cube_seeds":sum(row["raw_cube_seeds"] for row in inputs),
             "all_coupled_highest_columns":sum(row["complete_coupled_highest_columns"] for row in inputs),
             "active_ghost_types":97,"active_scalar_copies":sum(row["scalar_copies"] for row in active),
             "active_raw_cube_seeds":sum(row["raw_cube_seeds"] for row in active),
             "active_coupled_highest_columns":sum(row["complete_coupled_highest_columns"] for row in active),
             "original_variables":30112,"possible_output_labels":190,
             "all_input_output_pairs":sum(row["input_types"] for row in outputs),
             "all_adjoint_coupling_multiplicities":sum(row["adjoint_coupling_multiplicities"] for row in outputs),
             "literal_zero_exterior_weight_outputs":93,"weight_feasible_outputs":97,
             "weight_feasible_input_output_pairs":sum(row["input_types"] for row in feasible),
             "weight_feasible_adjoint_coupling_multiplicities":sum(row["adjoint_coupling_multiplicities"] for row in feasible),
             "inputs":inputs,"outputs":outputs,"stages":stages,
             "source_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),HERE/"global_spectator_plan.cpp")},
             "input_sha256":sha256((HERE/"review-receipt.json").read_bytes()).hexdigest(),
             "scope":"Exact planning dimensions and complete incidence possibilities. A weight-feasible route need not have a nonzero actual ghost factor. No native differential rank, full scalar solve, or score credit is claimed.","score_credit":0}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k not in ("inputs","outputs","stages","source_sha256")}),flush=True)


if __name__=="__main__":main()
