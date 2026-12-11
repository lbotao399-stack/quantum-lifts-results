"""Disclose only the fresh group and complete charge window inside the clock."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import time


def disclose(colours,minimum,maximum,output):
    if os.environ.get("QUANTUM_TRIAL_ENVELOPE")!="1":
        raise RuntimeError("The permanent resource clock must start before task disclosure")
    if type(colours) is not int or colours<3 or not 1<=minimum<=maximum<=29:
        raise ValueError("A full native SU(N),N>=3 finite degree window is required")
    exposures=json.loads(Path(__file__).with_name("EXPOSURES.json").read_bytes())
    for previous in exposures["explicitly_exposed_proposed_tasks"]:
        first,last=previous["total_dotted_degree"]
        if previous["colours"]==colours and max(first,minimum)<=min(last,maximum):
            raise ValueError("This task overlaps an explicitly exposed pre-freeze task; its clock cannot be reset")
    for previous in exposures["known_mathematical_controls"]:
        if previous["colours"]==colours and minimum<=sum(previous["shape"])<=maximum:
            raise ValueError("This task includes an exposed mathematical control")
    task=dict(gauge="SU",colours=colours,total_dotted_degree=[minimum,maximum],theta_degrees=[0,0,0])
    if output.exists():raise ValueError("A task disclosure is immutable and cannot overwrite an earlier task")
    output.write_text(json.dumps(task,indent=2)+"\n")
    receipt=dict(schema="permanent-clock-task-disclosure-v1",task_sha256=sha256(output.read_bytes()).hexdigest(),
                 disclosed_monotonic_ns=time.monotonic_ns(),task=task,
                 inputs="Only the group and complete charge window; no candidate, rank, relation matrix or answer",
                 next_step="Publish these exact task bytes prospectively before any mathematical task calculation. The permanent clock continues without reset.")
    output.with_name("DISCLOSURE.json").write_text(json.dumps(receipt,indent=2)+"\n")
    return receipt


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--minimum-degree",type=int,required=True)
    parser.add_argument("--maximum-degree",type=int,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(disclose(args.colours,args.minimum_degree,args.maximum_degree,args.out.resolve()),indent=2))
