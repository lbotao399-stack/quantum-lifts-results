"""Compare the discovered Taylor diagram with the prospectively frozen public inventory."""
import argparse
from collections import Counter
from hashlib import sha1
import json
from pathlib import Path

from degree_ten_census import digest, read
from review_schur_census import coefficients
from schur_characters import branching


def blob(path):
    raw=path.read_bytes()
    return sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()


def family(repository,data,ledger,evidence,report):
    registration=data/"su4-pure-dotted-registration.json"
    trial=read(registration)
    scan=data/"su4-pure-dotted-index-scan.json"
    stable=data/"su4-pure-stable.json"
    cycle=data/"su4-pure-rational-cycle.json"
    review=data/"su4-pure-rational-cycle-review.json"
    screen,limit,finite,checked=map(read,(scan,stable,cycle,review))
    a,b=screen["selected"]
    if (screen["registration_sha256"]!=digest(registration) or a!=b
            or any(r["scan_sha256"]!=digest(scan) for r in (limit,finite))
            or checked["cycle_sha256"]!=digest(cycle) or any(limit["stable_negative_by_length"])
            or not checked["highest_weight"] or not checked["diagonal_coefficients"]
            or any(v for _,_,v in checked["proper_negative"])):
        raise ValueError("The stable, finite or primitive certificates disagree")
    if blob(evidence)!=trial["known_inventory"]["current_blob"] or blob(report)!="7a6f2e1d5c21831db92f089dae2870a200f1852c":
        raise ValueError("The pre-search evidence ledger or linked manuscript has changed")
    manifest=ledger/"ARTIFACTS.json"
    if blob(manifest)!="7555cf1cc9e02c5504e5464510cfab2f6934f912":
        raise ValueError("The archived public claim inventory has changed")
    files={r["path"]:r["sha256"] for r in read(manifest)["files"]}
    inputs=["claims.json","advertised-native-inputs.json","inventory/manifest.json"]
    if any(digest(ledger/f)!=files[f] for f in inputs):
        raise ValueError("The reconstructed public inventory differs from its frozen bytes")
    claim_data,native,inventory=[read(ledger/f) for f in inputs]
    claims={r["id"]:r for r in claim_data["claims"]}
    q=a+b
    shape=(a,b)
    diagrams,table=coefficients(q,repository)
    position=diagrams.index(shape)
    levels,charges=Counter(),Counter()
    support=set()
    for w,row in table.items():
        m=branching(w).get(shape,0)
        if m!=row[position]:
            raise ArithmeticError("The two Taylor branching calculations disagree")
        if m:
            j=2*q+sum(w[:2])
            levels[j]+=m
            charges[j]+=1
            support.add(w[2:]+w[:2])
    if min(levels)<=28:
        raise ArithmeticError("The diagram overlaps the historical four-colour frontier")
    y=finite["length"]
    direct=[]
    related=[]
    matched_inputs=Counter()
    def inspect(node,address,claim_ids):
        if isinstance(node,dict):
            w=node.get("native_weight",[])
            if isinstance(w,list) and len(w)==5 and all(type(k)==int for k in w):
                if tuple(w) in support and node.get("letter_length")==y:
                    related.append(dict(address=address,claims=claim_ids,weight=w))
                    matched_inputs.update(claim_ids)
            for k,v in node.items():
                inspect(v,address+"/"+k,claim_ids)
        elif isinstance(node,list):
            for k,v in enumerate(node):
                inspect(v,address+"/"+str(k),claim_ids)
    for index,r in enumerate(native["records"]):
        obj=r["native_input"]
        if tuple(obj["native_weight"]) in support and obj["letter_length"]==y:
            direct.append(r["id"])
        inspect(r,str(index),r["claim_ids"])
    old=claims["historical-class-su4-threshold"]["charges"]
    if (old["letter_length"]!=y or sum(old["native_weight"])!=q
            or tuple(old["native_weight"]) in support or direct):
        raise ArithmeticError("An old primary requires a new comparison")
    # Retain kinematically generated slots even when the original class has
    # different charges or a different gauge algebra.
    return dict(registration_sha256=digest(registration),inputs_sha256={p.name:digest(p) for p in (scan,stable,cycle,review)},
                diagram=shape,component_dimensions=dict(sorted(levels.items())),component_charges=dict(sorted(charges.items())),
                source_commit=trial["known_inventory"]["baseline"].split(":")[0],baseline_manifest_blob=blob(manifest),
                public_claims=len(claims),quantified_domains=len(native["quantified_charge_domains"]),
                documents=inventory["document_count"],native_inputs=len(native["records"]),
                registered_evidence_entries=len(read(evidence)),registered_evidence_blob=blob(evidence),
                direct_native_matches=direct,derived_slot_matches=related,derived_claim_ids=sorted(matched_inputs),
                previous_threshold=old,threshold_diagram_multiplicity=0,
                frozen_unbounded_families=[r["id"] for r in native["unbounded_families"]],
                linked_manuscript_blob=blob(report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--ledger",type=Path,required=True)
    p.add_argument("--frozen-evidence",type=Path,required=True)
    p.add_argument("--linked-report",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=p.parse_args()
    result=family(args.repository.resolve(),args.data,args.ledger,args.frozen_evidence,args.linked_report)
    raw=(json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The frozen family comparison differs")
    print(result["component_dimensions"],len(result["derived_slot_matches"]),result["derived_claim_ids"])
