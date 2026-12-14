"""Combine four independently completed exact scalar-factor receipts.
No missing shard, duplicate input, or inconsistent archive is accepted.
The result concerns only the complete differentiated-scalar factor operator.
"""
import argparse
import json
from pathlib import Path
from hashlib import sha256

HERE=Path(__file__).resolve().parent
PLAN=HERE.parent/"f4_matter_extension_20261213"/"review_global_plan.json"
MATRIX="c224afe781a2139903282f93e179bf5601779bfae25091a5064a21ef32a3f8b1"
GHOST="4934a9dac4d5b268c2bc7ffe28e727c5d8036ed5b0d81612dd0f417519690dac"
ROWS="b1a1c1c983eb6beb17d59a4ef3a1ad40127ff00b2b1ec23cea659c4d8668f385"
EXPECTED=[(48,33748,379,1656102),(48,35145,465,1946931),(47,32738,571,1891799),(47,24371,482,1323514)]
GLOBAL=dict(active=97,ghost_columns=182,original_variables=30112,raw_width=126002,routes=1897,couplings=2029)

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def combine(root):
    assert digest(PLAN)=="ca3da013370ddbd26dc4a7bae90113c39a42ec12bbb5f76a1e9d52469011488a"
    labels=sorted(tuple(x["weight"]) for x in json.loads(PLAN.read_text())["input_checks"])
    assert len(labels)==len(set(labels))==190
    source=digest(HERE/"factored_shard_review.py")
    paths=[root/("factored-shard-"+str(i)+".json") for i in range(4)]
    records=[json.loads(p.read_text()) for p in paths]
    for i,v in enumerate(records):
        assert v["passed"] is True and v["shard"]==i
        assert v["labels"]==[list(x) for x in labels[i::4]]
        assert (len(v["labels"]),v["shard_width"],v["shard_routes"],v["independent_rows"])==EXPECTED[i]
        assert v["matrix_sha256"]==MATRIX and v["ghost_sha256"]==GHOST and v["rows_sha256"]==ROWS
        assert v["source_sha256"]==source and v["score_credit"]==0
        assert all(v[k]==n for k,n in GLOBAL.items())
        assert v["independent_blocks"]>0 and v["independent_coefficients"]>=v["nonzero_factor_coefficients"]>=v["independent_rows"]
    assert len({v["extra_sha256"] for v in records})==1
    for local,glob in (("shard_active","active"),("shard_ghost","ghost_columns"),("shard_variables","original_variables"),("shard_width","raw_width"),("shard_routes","routes"),("shard_couplings","couplings")):
        assert sum(v[local] for v in records)==GLOBAL[glob]
    fields=("independent_blocks","independent_rows","independent_coefficients","nonzero_factor_coefficients","virtual_product_rows","virtual_product_coefficients")
    sums={k:sum(v[k] for v in records) for k in fields}
    assert sums["independent_rows"]==6818346
    return dict(passed=True,scope="Complete disjoint exact native marked scalar factor replay; all 190 input types; no differential decision",
        **GLOBAL,**sums,matrix_sha256=MATRIX,ghost_sha256=GHOST,rows_sha256=ROWS,
        extra_sha256=records[0]["extra_sha256"],source_sha256=source,
        aggregator_sha256=digest(Path(__file__)),shard_receipts={p.name:digest(p) for p in paths},
        elapsed_nanoseconds_sum=sum(v["elapsed_nanoseconds"] for v in records),score_credit=0)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipts",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    result=combine(a.receipts)
    a.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)

if __name__=="__main__":main()
