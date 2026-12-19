"""Recover authenticated complete spectator records and solve only missing rows.
A shard partitions independent equation families, never the native variables.
The interrupted gzip member may lack its trailer; only complete lines with
matching successful solve log entries are recoverable.
"""
import argparse, gzip, json
from collections import defaultdict
from pathlib import Path
import full_raw_row_equations as old
import padic_raw_row_equations as solver

def recovered(path, logs, label, shard):
    allowed={v["spectator"]:v for v in logs}
    assert len(allowed)==len(logs)
    result={}
    try:
        with gzip.open(path,"rt") as f:
            for line in f:
                if not line.endswith("\n"): break
                v=json.loads(line)
                i=v["spectator_index"]
                if i not in allowed: break
                a=allowed[i]
                d=v["minor_determinant"]
                assert v["output"]==a["output"]==list(map(int,label))
                assert v["copies"]==a["copies"] and v["raw_columns"]==a["columns"]
                assert len(v["original_row_labels"])==a["rows"]
                assert len(v["selected_literal_rows"])==len(v["minor_columns"])==a["independent_rows"]
                assert len(d)==a["det_length"] and d[-32:]==a["det_tail"] and d!="0"
                assert v["reconstruction_checks"]==a["rows"]*a["columns"]
                assert i not in result
                if i%4==shard: result[i]=v
    except (EOFError, gzip.BadGzipFile):
        # The exact artifact ZIP hash is checked before extraction. Only
        # finished JSON lines also present in the successful solve log survive.
        pass
    return result

def metadata(stage,routes,mu,types):
    groups=defaultdict(dict)
    with gzip.open(stage,"rt") as f:
        for line in f:
            label,ng,ns,width,i,copies,off,dim,nc,n=json.loads(line)
            label=tuple(label)
            assert label not in groups[i] and copies==types[i][1]
            nc0,ghost=routes[label][mu]
            assert nc==nc0 and ghost
            marks=set()
            for _ in range(n):
                a=f.readline().split()
                assert len(a)==2+dim*nc
                k=tuple(map(int,a[:2]))
                assert k not in marks
                marks.add(k)
            groups[i][label]=(ng,ns,width,off,dim,ghost,marks,n)
    return groups

def verify_metadata(v,entries,types,i,mu):
    keys=sorted({(m,p,w) for ng,ns,width,off,dim,g,marks,n in entries.values()
                 for m,p in marks for w in g})
    specs=[];columns=0
    for label,(ng,ns,width,off,dim,g,marks,n) in sorted(entries.items()):
        specs.append(dict(label=list(label),ghost_columns=ng,scalar_copies=ns,raw_width=width,
                          raw_offset=off,seed_count=dim,column_offset=columns))
        columns+=dim*ng
    assert v["output"]==list(mu) and v["spectator_index"]==i and v["copies"]==types[i][1]
    assert v["incident_inputs"]==specs and v["raw_columns"]==columns
    assert v["original_row_labels"]==[list(k) for k in keys]
    assert v["reconstruction_checks"]==len(keys)*columns
    original=set(keys);selected=set()
    for key,row in v["selected_literal_rows"]:
        k=tuple(key)
        assert k in original and k not in selected
        selected.add(k)
        cols=[c for c,a in row]
        assert cols==sorted(set(cols)) and all(0<=c<columns for c in cols)
        assert all(a!="0" for c,a in row)
    pivots=v["minor_columns"]
    assert len(pivots)==len(selected) and len(set(pivots))==len(pivots)
    assert all(0<=j<columns for j in pivots)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","matrix","extra","full-review","work","output","partial","log-receipt"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--label",required=True)
    p.add_argument("--shard",required=True,type=int,choices=range(4))
    args=p.parse_args()
    review=json.loads(args.full_review.read_text())
    assert review["passed"] and all(review[k]==n for k,n in old.GLOBAL.items())
    assert review["independent_rows"]==6818346 and review["matrix_sha256"]==old.MATRIX
    assert old.digest(args.matrix)==old.MATRIX and old.digest(args.ghost)==old.GHOST and old.digest(args.rows)==old.ROWS
    assert old.digest(args.extra)==review["extra_sha256"]
    inputs,routes,_=old.load(args);types=old.types_from_extra(args.extra)
    mu=tuple(map(int,args.label))
    registry=json.loads(args.log_receipt.read_text())
    assert args.label in registry
    # The second attempt has at least as many complete log entries for
    # each still-missing label. Its archive is the pinned input.
    records=registry[args.label][-1]["records"]
    prior=recovered(args.partial,records,args.label,args.shard)
    args.work.mkdir(parents=True,exist_ok=False)
    args.output.mkdir(parents=True,exist_ok=False)
    counts=old.stage(args,inputs,routes,types,[mu])
    stage=args.work/(args.label+".stage.gz")
    groups=metadata(stage,routes,mu,types)
    assert sum(n for e in groups.values() for *_,n in e.values())==counts[mu]
    assert set(prior)<=set(groups)
    selected={i for i in groups if i%4==args.shard}
    restored={i:v for i,v in prior.items() if i in selected}
    for i,v in restored.items(): verify_metadata(v,groups[i],types,i,mu)
    missing=selected-set(restored)
    temp=stage.with_suffix(".filtered.gz")
    factor_count=0
    with gzip.open(stage,"rt") as f,gzip.open(temp,"wt",compresslevel=1) as g:
        for line in f:
            i=json.loads(line)[4];n=json.loads(line)[-1]
            if i in missing: g.write(line);factor_count+=n
            for _ in range(n):
                row=f.readline()
                assert row
                if i in missing:g.write(row)
    temp.replace(stage)
    native={}
    if missing:
        old.independent_rows=solver.blocked_rows
        rec=old.output_equations(args,mu,routes,types,factor_count)
        with gzip.open(args.output/(args.label+".equations.jsonl.gz"),"rt") as f:
            for line in f:
                v=json.loads(line);i=v["spectator_index"]
                assert i in missing and i not in native
                verify_metadata(v,groups[i],types,i,mu)
                native[i]=v
        assert set(native)==missing and rec["factor_rows"]==factor_count
    all_rows=restored|native
    assert set(all_rows)==selected and not set(restored)&set(native)
    dest=args.output/(args.label+"-"+str(args.shard)+".equations.jsonl.gz")
    with gzip.open(dest,"wt",compresslevel=3) as f:
        for i in sorted(all_rows): f.write(json.dumps(all_rows[i],separators=(",",":"))+"\n")
    if missing:(args.output/(args.label+".equations.jsonl.gz")).unlink()
    receipt=dict(passed=True,output=list(mu),shard=args.shard,all_spectators=sorted(groups),
                 restored=sorted(restored),computed=sorted(native),factor_rows=sum(n for i in selected for *_,n in groups[i].values()),
                 full_factor_rows=counts[mu],original_equations=sum(len(v["original_row_labels"])*v["copies"] for v in all_rows.values()),
                 independent_literal_equations=sum(len(v["selected_literal_rows"])*v["copies"] for v in all_rows.values()),
                 reconstruction_checks=sum(v["reconstruction_checks"] for v in all_rows.values()),
                 equations_sha256=old.digest(dest),partial_sha256=old.digest(args.partial),source_sha256=old.digest(Path(__file__)),
                 matrix_sha256=old.MATRIX,full_review_sha256=old.digest(args.full_review),score_credit=0)
    (args.output/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)
if __name__=="__main__":main()
