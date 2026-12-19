"""Authenticate every output packet from both native campaigns.

Old packets are accepted only when the recovery manifest matches every
spectator log record. New packets must have a successful worker receipt.
No partial gzip packet or unregistered label can enter the complete set.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(2**20),b""):
            h.update(chunk)
    return h.hexdigest()

def label(x):
    return "".join(map(str,x))

def audit_packet(path,expected):
    rec=json.loads(path.read_text())
    assert rec["passed"] and rec["output"]==expected["output"]
    for k in ("original_equations","independent_literal_equations","reconstruction_checks"):
        if k in expected:
            assert rec[k]==expected[k]
    keys=("spectator","copies","rows","columns","independent_rows")
    if "spectator_records" in expected:
        assert [{k:r[k] for k in keys} for r in rec["spectator_records"]]==expected["spectator_records"]
    if "equations_sha256" in expected:
        assert rec["equations_sha256"]==expected["equations_sha256"]
    data=path.with_name(label(rec["output"])+".equations.jsonl.gz")
    assert digest(data)==rec["equations_sha256"]
    counts=dict(original_equations=0,independent_literal_equations=0,reconstruction_checks=0)
    seen=set()
    with gzip.open(data,"rt") as f:
        for r in rec["spectator_records"]:
            v=json.loads(next(f))
            assert v["output"]==rec["output"] and v["spectator_index"]==r["spectator"]
            assert r["spectator"] not in seen
            seen.add(r["spectator"])
            assert v["copies"]==r["copies"] and v["raw_columns"]==r["columns"]
            assert len(v["original_row_labels"])==r["rows"]
            assert len(v["selected_literal_rows"])==len(v["minor_columns"])==r["independent_rows"]
            assert v["minor_determinant"]==r["minor_determinant"] and v["minor_determinant"]!="0"
            assert v["reconstruction_checks"]==r["rows"]*r["columns"]
            rowkeys={tuple(x) for x in v["original_row_labels"]}
            assert len(rowkeys)==r["rows"]
            selected={tuple(x[0]) for x in v["selected_literal_rows"]}
            assert len(selected)==r["independent_rows"] and selected<=rowkeys
            assert len(set(v["minor_columns"]))==r["independent_rows"]
            assert all(0<=j<r["columns"] for j in v["minor_columns"])
            counts["original_equations"]+=r["rows"]*r["copies"]
            counts["independent_literal_equations"]+=r["independent_rows"]*r["copies"]
            counts["reconstruction_checks"]+=r["rows"]*r["columns"]
        assert not f.read().strip()
    assert all(rec[k]==n for k,n in counts.items())
    return dict(output=rec["output"],equations_sha256=rec["equations_sha256"],factor_rows=rec["factor_rows"],**counts)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("manifest","prior","new","worker","output"):
        p.add_argument("--"+arg,type=Path,required=True)
    args=p.parse_args()
    m=json.loads(args.manifest.read_text())
    assert m["run_id"]==49439691891
    matrix="c224afe781a2139903282f93e179bf5601779bfae25091a5064a21ef32a3f8b1"
    outputs={}
    for j in m["jobs"]:
        root=args.prior/j["artifact"]["name"]
        for k in ("restored","native"):
            for expected in j[k]:
                out=tuple(expected["output"])
                assert out not in outputs
                paths=list(root.rglob(label(out)+".receipt.json"))
                assert len(paths)==1
                outputs[out]=audit_packet(paths[0],expected)
    assert len(outputs)==43
    for k in ("original_equations","independent_literal_equations","reconstruction_checks"):
        assert sum(v[k] for v in outputs.values())==m["totals"][k]
    worker_sha=digest(args.worker)
    review_sha=None
    for expected in m["missing"]:
        out=tuple(expected)
        assert out not in outputs
        root=args.new/("blocked-raw-"+label(out))
        paths=list(root.rglob("receipt.json"))
        assert len(paths)==1
        r=json.loads(paths[0].read_text())
        assert r["passed"] and r["output"]==expected and r["matrix_sha256"]==matrix
        assert r["source_sha256"]==worker_sha
        if review_sha is None: review_sha=r["full_review_sha256"]
        assert r["full_review_sha256"]==review_sha
        outputs[out]=audit_packet(paths[0].with_name(label(out)+".receipt.json"),
                                  dict(output=expected,equations_sha256=r["equations_sha256"]))
    assert len(outputs)==72 and set(outputs)=={tuple(x) for x in m["all_outputs"]}
    total={k:sum(v[k] for v in outputs.values()) for k in ("factor_rows","original_equations","independent_literal_equations","reconstruction_checks")}
    assert total["factor_rows"]==6818346
    result=dict(passed=True,scope="Complete raw differentiated-scalar original equations before scalar transfer and matter",
                outputs=72,recovered=43,computed=29,matrix_sha256=matrix,full_review_sha256=review_sha,
                score_credit=0,**total,output_receipts=[outputs[x] for x in sorted(outputs)])
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))

if __name__=="__main__":
    main()
