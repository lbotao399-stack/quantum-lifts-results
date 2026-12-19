"""Assemble four disjoint spectator shards into a standard complete output packet."""
import argparse,gzip,heapq,json
from contextlib import ExitStack
from pathlib import Path
from combine_block_raw import digest,audit_packet

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--label",required=True)
    for name in ("input","output","worker"):
        p.add_argument("--"+name,required=True,type=Path)
    a=p.parse_args();mu=list(map(int,a.label));a.output.mkdir()
    recs=[];paths=[]
    for i in range(4):
        root=a.input/("spectator-"+a.label+"-"+str(i))
        r=json.loads((root/"receipt.json").read_text())
        f=root/(a.label+"-"+str(i)+".equations.jsonl.gz")
        assert r["passed"] and r["output"]==mu and r["shard"]==i
        assert r["source_sha256"]==digest(a.worker) and r["equations_sha256"]==digest(f)
        assert not set(r["restored"])&set(r["computed"])
        assert sorted(r["restored"]+r["computed"])==[j for j in r["all_spectators"] if j%4==i]
        recs.append(r);paths.append(f)
    for k in ("all_spectators","full_factor_rows","matrix_sha256","full_review_sha256","partial_sha256"):
        assert all(r[k]==recs[0][k] for r in recs)
    assert sum(r["factor_rows"] for r in recs)==recs[0]["full_factor_rows"]
    dest=a.output/(a.label+".equations.jsonl.gz");records=[]
    def rows(f,r):
        seen=[]
        for line in f:
            v=json.loads(line);i=v["spectator_index"]
            assert v["output"]==mu and i%4==r["shard"]
            seen.append(i)
            yield i,line,v
        assert seen==sorted(r["restored"]+r["computed"])
    with ExitStack() as stack,gzip.open(dest,"wt",compresslevel=3) as out:
        streams=[rows(stack.enter_context(gzip.open(f,"rt")),r) for f,r in zip(paths,recs)]
        for i,line,v in heapq.merge(*streams,key=lambda x:x[0]):
            assert not records or records[-1]["spectator"]<i
            records.append(dict(spectator=i,copies=v["copies"],rows=len(v["original_row_labels"]),
                                columns=v["raw_columns"],independent_rows=len(v["selected_literal_rows"]),
                                minor_determinant=v["minor_determinant"]))
            out.write(line)
    assert [x["spectator"] for x in records]==recs[0]["all_spectators"]
    counts=dict(original_equations=sum(x["rows"]*x["copies"] for x in records),
                independent_literal_equations=sum(x["independent_rows"]*x["copies"] for x in records),
                reconstruction_checks=sum(x["rows"]*x["columns"] for x in records))
    assert all(sum(r[k] for r in recs)==n for k,n in counts.items())
    result=dict(passed=True,output=mu,factor_rows=recs[0]["full_factor_rows"],spectator_records=records,
                equations_sha256=digest(dest),**counts)
    path=a.output/(a.label+".receipt.json");path.write_text(json.dumps(result,indent=2)+"\n")
    audited=audit_packet(path,dict(output=mu,equations_sha256=result['equations_sha256'],**counts))
    assert audited["equations_sha256"]==result["equations_sha256"]
    summary=dict(passed=True,output=mu,matrix_sha256=recs[0]["matrix_sha256"],
                 full_review_sha256=recs[0]["full_review_sha256"],source_sha256=digest(a.worker),
                 equations_sha256=result["equations_sha256"],restored=sum(len(r["restored"]) for r in recs),
                 computed=sum(len(r["computed"]) for r in recs),score_credit=0,**counts)
    (a.output/"receipt.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))
if __name__=="__main__":main()
