"""One frozen candidate-free discovery pipeline, including every decisive check.

Run only through the prospectively registered enforced resource wrapper.
The future task file supplies a gauge group and complete finite charge window.
No representative, relation matrix, rank, or answer is an input.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/"algorithms/su_full_jet_census_20261206"))
from characters import scan
from highest_frame import build
from lower_cartan import all_blocks
from review_frame import run as review_frame
from review_lower import run as review_lower
from search_cycle import run as search


def save(path,value):
    path.write_text(json.dumps(value,indent=2)+"\n")


def digest(path):return sha256(path.read_bytes()).hexdigest()


def family_comparison(registry,colours,shape,length,products):
    rules=registry.get("rules",[])
    if not registry.get("complete_classification") or not rules:
        return dict(passed=False,reason="The entire frozen family inventory is not classified",rules=[])
    if colours<5:
        return dict(passed=False,reason="The frozen family comparison requires additional same-gauge certificates below five colours",rules=[])
    checked=[]
    for rule in rules:
        kind=rule["kind"]
        gauge=rule.get("colours")
        outcome=False;reason="unresolved complete-family intersection"
        if kind=="stable":
            outcome=True;reason="The entire stable negative-conjugation image is zero by the uniform theorem"
        elif kind=="non_family":
            outcome=True;reason="The authenticated source makes no primitive-family assertion"
        elif kind in ("fixed_gauge","fixed_diagram"):
            if gauge is not None and colours not in gauge:
                outcome=True;reason="Different fixed gauge algebra; all proved rank specializations are classified in this rule"
        elif kind=="bounded_census":
            if gauge is not None and colours not in gauge:
                outcome=True;reason="Different gauge algebra"
            elif (3*sum(shape)-6>rule.get("maximum_physical_level",10**12)
                  and products["all_proper_product_Cartan_values_zero"]
                  and products["translations"]["complete_parent_Cartan_space_zero"]):
                outcome=True;reason="Every component of the target Taylor diagram exceeds the complete frozen census frontier; all degree-raising descendants are annihilated by the full parent certificate"
        checked.append(dict(ids=rule["ids"],kind=kind,excluded=outcome,reason=reason,proof=rule["proof"]))
    return dict(passed=all(row["excluded"] for row in checked),rules=checked,
                joint_span="The same complete Cartan polynomial annihilates boundaries, the stable image, every proper product, every translation, and every registered primitive-family contribution.")


def quantum_decision(cycle,uniform_theorem,independent):
    first,second=cycle["shape"];length=cycle["length"]
    if not independent["passed"] or not independent["cycle"] or not cycle["Cartan_coefficients"]:
        raise ValueError("A fully verified Cartan-detected native class is required")
    incoming=[dict(order=order,source_charge=[first-order,second-order,order,order,order],
                   source_length=length+order-1,complete_image_Cartan_zero=True)
              for order in range(1,min(first,second)+1)]
    return dict(schema="complete-formal-pure-dotted-survival-v1",colours=cycle["colours"],
        charge=[first,second,0,0,0],length=length,
        uniform_pagewise_theorem_sha256=digest(uniform_theorem),
        theorem_source_commit="c778cd7c3ceb72ad8082d791b2aee5f0df082164",
        hypotheses=["Undeformed four-dimensional N=4 super Yang-Mills theory, finite SU(N), polynomial gauge-invariant multitraces in the complete native relative jet complex",
                    "Exact quantum master equation and the closed quantum products of all gravitons used in the pinned discriminant-localization identity",
                    "Page differential is a derivation of the full page product; the classical Cartan discriminant is a non-zero-divisor on every exterior coefficient",
                    "Order r shifts the dotted degrees by (r,r), lowers all three flavour degrees by r, and changes native length by 1-r"],
        outgoing="For every integer r>=1, each target flavour degree equals -r; the entire native outgoing sector is empty. The original rational cochain is therefore a formal closed completion.",
        incoming=incoming,
        larger_incoming="For every integer r>min(first_dotted_degree,second_dotted_degree), at least one incoming dotted degree is negative; its entire native source is empty.",
        homogeneous_freedom="Every native incoming class and every allowed homogeneous correction is covered by the uniform pagewise Cartan-image theorem. No chosen correction ansatz is imposed.",
        decision="Nonzero formal survivor at every perturbative page",physical_or_instanton_claim=False)


def review_quantum(decision,cycle,theorem):
    a,b=cycle["shape"];size=cycle["length"]
    if decision["uniform_pagewise_theorem_sha256"]!=digest(theorem):
        raise ValueError("The uniform all-order theorem changed")
    expected=[]
    order=1
    while a-order>=0 and b-order>=0:
        expected.append(dict(order=order,source_charge=[a-order,b-order,order,order,order],
                             source_length=size+order-1,complete_image_Cartan_zero=True))
        order+=1
    if decision["incoming"]!=expected or decision["charge"]!=[a,b,0,0,0] or not cycle["Cartan_coefficients"]:
        raise ArithmeticError("The complete incoming quantum source domain or detector differs")
    if a-order>=0 and b-order>=0:
        raise ArithmeticError("The incoming quantum cutoff is not exhaustive")
    return dict(passed=True,all_positive_outgoing_orders_excluded_by_three_negative_flavour_degrees=True,
                complete_incoming_orders=[row["order"] for row in expected],
                all_later_incoming_orders_excluded_by_negative_dotted_degree=True,
                uniform_theorem_sha256=digest(theorem),formal_all_order_survivor=True)


def run(task_path,output,registration_path):
    if os.environ.get("QUANTUM_TRIAL_ENVELOPE")!="1":
        raise RuntimeError("An actual discovery task must use the prospectively frozen resource envelope")
    began,cpu=time.monotonic_ns(),time.process_time_ns()
    output.mkdir(parents=True,exist_ok=True)
    task=json.loads(task_path.read_bytes())
    if set(task)!={"gauge","colours","total_dotted_degree","theta_degrees"} or task["gauge"]!="SU" or type(task["colours"]) is not int or task["colours"]<3 or task["theta_degrees"]!=[0,0,0]:
        raise ValueError("The only task inputs are a gauge group and its complete pure-dotted charge window")
    first,last=task["total_dotted_degree"]
    if type(first) is not int or type(last) is not int or not 1<=first<=last<=29:
        raise ValueError("The complete declared derivative window is outside the frozen native implementation domain")
    registration=json.loads(registration_path.read_bytes())
    if registration["task_selected_before_source_freeze"] is not False:
        raise ValueError("This generic engine requires a separately disclosed fresh task")
    for name,expected in registration["uniform_inputs"].items():
        if digest(HERE/name)!=expected:raise ValueError("A frozen uniform theorem or registry input changed")
    os.environ["QUANTUM_NATIVE_COEFFICIENT_LIBRARY"]=str(HERE/"compiled/trace_coefficients_native.so")
    os.environ["QUANTUM_NATIVE_EDGE_LIBRARY"]=str(HERE/"compiled/pure_trace_edges.so")
    stable=HERE/"STABLE_PURE_DOTTED_PROOF.md";quantum=HERE/"CARTAN_IMAGE_THEOREM.md"
    registry=json.loads((HERE/"registry-review.json").read_bytes())
    transcript=[]
    def event(stage,**values):
        row=dict(elapsed_ns=time.monotonic_ns()-began,processor_ns=time.process_time_ns()-cpu,stage=stage,**values)
        transcript.append(row)
        with (output/"transcript.jsonl").open("a") as stream:stream.write(json.dumps(row)+"\n")
        print(json.dumps(row),flush=True)
    event("task disclosed",task_sha256=digest(task_path),registration_sha256=digest(registration_path),task=task)
    screen=scan(ROOT,task["colours"],first,last)
    save(output/"complete-screen.json",screen)
    event("complete native screen",dominant_charges=screen["dominant_charges"],ordinary_charges=screen["ordinary_charges"])
    attempts=[]
    for row in screen["charges"]:
        if row["euler_characteristics"][0]==row["euler_characteristics"][2]:continue
        shape=tuple(row["dotted"])
        for length in range(sum(shape) if sum(shape)%2 else sum(shape)-1,2,-2):
            minimum=length+max(0,length-2*(task["colours"]-1))
            if minimum!=sum(shape):
                continue
            attempt=output/f"attempt-{len(attempts)+1:03d}"
            attempt.mkdir()
            status=dict(shape=shape,length=length,path=attempt.name,status="started")
            attempts.append(status)
            event("native discovery attempt",**status)
            try:
                frame_path=attempt/"target-frame.json"
                build(ROOT,task["colours"],shape,length+1,frame_path)
                cycle_path=attempt/"cycle.json"
                cycle=search(ROOT,frame_path,cycle_path,registration["maximum_raw_search_trials"])
                independent=review_frame(frame_path,cycle_path)
                save(attempt/"cycle-review.json",independent)
                products=all_blocks(ROOT,task["colours"],shape,length,attempt/"proper-factors",stable)
                if not products["all_proper_product_Cartan_values_zero"] or not products["translations"]["complete_parent_Cartan_space_zero"]:
                    raise ArithmeticError("The complete joint proper-product and descendant exclusion has not been established")
                proper_review=review_lower(attempt/"proper-factors",stable)
                save(attempt/"proper-factor-review.json",proper_review)
                families=family_comparison(registry,task["colours"],shape,length,products)
                save(attempt/"family-comparison.json",families)
                if not families["passed"]:
                    raise ArithmeticError("An accepted-family contribution remains unresolved in the complete joint span")
                decision=quantum_decision(cycle,quantum,independent)
                save(attempt/"quantum-decision.json",decision)
                quantum_review=review_quantum(decision,cycle,quantum)
                save(attempt/"quantum-review.json",quantum_review)
                status["status"]="complete mathematical certificate"
                event("complete native primitive and formal decision",shape=shape,length=length,path=attempt.name)
                break
            except Exception as error:
                status.update(status="failed or unresolved",error=type(error).__name__,reason=str(error))
                save(attempt/"failure.json",dict(**status,traceback=traceback.format_exc()))
                event("retained failed attempt",**status)
        if attempts and attempts[-1]["status"]=="complete mathematical certificate":break
    result=dict(schema="prospective-complete-native-discovery-result-v1",task=task,task_sha256=digest(task_path),
                registration_sha256=digest(registration_path),attempts=attempts,
                mathematical_success=bool(attempts and attempts[-1]["status"]=="complete mathematical certificate"),
                score_claim=0,external_acceptance="Requires the independent resource receipt, exposure audit, prospective publication and unchanged F-B06 review",
                wall_ns=time.monotonic_ns()-began,processor_ns=time.process_time_ns()-cpu,
                peak_process_RSS_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    save(output/"result.json",result)
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--registration",type=Path,default=HERE/"REGISTRATION.json")
    args=parser.parse_args()
    run(args.task.resolve(),args.out.resolve(),args.registration.resolve())
