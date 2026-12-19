"""Exact factored global differentiated-scalar residual evaluator.
All cross-type cancellations are accumulated on their original keys.
Requires the complete reviewed scalar-factor archive and the independently
reviewed transfer kernel for each nonzero candidate input.
"""
import argparse
from pathlib import Path
import gzip
import json
import sqlite3
from time import monotonic_ns
from flint import fmpq_mat
from global_coupled_apply import q, labelstr, check_plan, kernel_data, types_from_extra
from global_raw_coupled_review import load, digest

def factor_blocks(path,inputs,routes,types):
    # Yield a complete input header, and then its literal block stream.
    # All dimensions and labels are authenticated against the ghost archive.
    with gzip.open(path,"rt") as f:
        assert f.readline().split()==["F4_FACTORED_V1","190"]
        for label,(ng,ns) in sorted(inputs.items()):
            rs=routes.get(label,{})
            line=f.readline().split()
            assert line[0]=="I" and list(map(int,line[1:8]))==[*label,ng,ns,len(rs)]
            width,nplans=map(int,line[8:])
            plans=[]
            offset=0
            for _ in range(nplans):
                kind,i,copies,off,dim=f.readline().split()
                i,copies,off,dim=map(int,(i,copies,off,dim))
                assert kind=="P" and 0<=i<len(types) and off==offset and dim>0
                assert not plans or plans[-1][0]<i
                spectator,expected_copies=types[i]
                assert copies==expected_copies
                plans.append((i,spectator,copies,off,dim))
                offset+=copies*dim
            assert offset==width and (ng>0 or not plans)
            def blocks():
                for mu,(nc,ghost) in sorted(rs.items()):
                    assert f.readline().split()==["R",*map(str,mu),str(nc),str(len(ghost))]
                    for word in sorted(ghost):assert f.readline().split()==["G",str(word)]
                    if not ghost:continue
                    for plan in plans:
                        i,spectator,copies,offset,dim=plan
                        line=f.readline().split()
                        assert line[:2]==["S",str(i)] and len(line)==3
                        n=int(line[2])
                        def rows():
                            for _ in range(n):
                                s=f.readline().split()
                                assert len(s)==2+dim*nc
                                mark,pair=map(int,s[:2])
                                assert 0<=mark<52 and pair.bit_count()==2 and pair>>52==0
                                yield mark,pair,tuple(map(q,s[2:]))
                        yield mu,plan,ghost,rows()
            yield label,ng,ns,width,plans,blocks()
        assert not f.read().strip()

def apply(args,inputs,routes,types):
    manifest=json.loads(args.kernel_manifest.read_text())
    columns=json.loads(args.witness.read_text())["columns"]
    n=len(columns);assert n>0 and all(len(v)==30112 for v in columns)
    witness=[list(map(q,v)) for v in columns]
    # A disk-backed exact sum avoids an incomplete sparse residual when
    # cross-input contributions meet. SQLite stores rational strings.
    assert not args.database.exists()
    db=sqlite3.connect(args.database)
    db.execute("PRAGMA synchronous=OFF")
    db.execute("PRAGMA journal_mode=MEMORY")
    db.create_function("radd",2,lambda a,b:str(q(a)+q(b)))
    db.execute("CREATE TABLE residual(mu TEXT,i INTEGER,copy INTEGER,mark INTEGER,pair INTEGER,word INTEGER,k INTEGER,value TEXT,PRIMARY KEY(mu,i,copy,mark,pair,word,k)) WITHOUT ROWID")
    stmt="INSERT INTO residual VALUES(?,?,?,?,?,?,?,?) ON CONFLICT(mu,i,copy,mark,pair,word,k) DO UPDATE SET value=radd(value,excluded.value)"
    offset=0;used=[];contributions=0
    for label,ng,ns,width,plans,blocks in factor_blocks(args.matrix,inputs,routes,types):
        count=ng*ns
        values=[[w[offset+s*ng+j] for j in range(ng) for w in witness] for s in range(ns)]
        offset+=count
        active=bool(count and any(x for row in values for x in row))
        if active:
            # Each nonzero candidate block requires its complete independently
            # reviewed native transfer kernel. Zero blocks are not removed
            # from the ambient domain; they contribute the exact zero vector.
            record=manifest[labelstr(label)]
            path=Path(record["kernel"])
            plan_path=Path(record["plans"])
            review_path=Path(record["review"])
            assert digest(path)==record["kernel_sha256"]
            assert digest(plan_path)==record["plans_sha256"]
            assert digest(review_path)==record["review_sha256"]
            review=json.loads(review_path.read_text())
            assert review["status"]=="verified_full_type" and review["complete_scalar_membership_verified"]
            assert tuple(review["input_weight"])==label and review["complete_scalar_copies"]==ns
            # The exact independent review must authenticate these files,
            # not merely a differently chosen basis of the same dimension.
            reviewed=review["complete_input_sha256"]
            for filename,expected in (("kernel.txt",record["kernel_sha256"]),("plans.txt",record["plans_sha256"])):
                hashes={v for p,v in reviewed.items() if Path(p).name==filename}
                assert hashes=={expected}
            check_plan(plan_path.read_bytes(),plans,width,ns)
            K=kernel_data(path.read_bytes(),plans,width,ns)
            raw=K*fmpq_mat(values)
            used.append(dict(label=label,kernel_sha256=record["kernel_sha256"],review_sha256=record["review_sha256"]))
        for mu,plan,ghost,rows in blocks:
            if not active:
                for _ in rows:pass
                continue
            i,spectator,copies,off,dim=plan
            key_mu=",".join(map(str,mu))
            nc=len(next(iter(ghost.values())))//ng
            # Each ghost word gives a complete coupling by ghost-column matrix.
            # Contract it with the candidate once, before the marked scalar rows.
            # The original key includes the ghost word and the spectator copy.
            G={word:tuple(map(q,g)) for word,g in ghost.items()}
            prepared={}
            for copy in range(copies):
                for word,g in G.items():
                    prepared[copy,word]=fmpq_mat([
                        [sum((g[c*ng+j]*raw[off+h*copies+copy,j*n+k]
                              for j in range(ng)),q(0)) for k in range(n)]
                        for c in range(nc) for h in range(dim)])
            pending=[]
            for mark,pair,a in rows:
                A=fmpq_mat([list(a)])
                for (copy,word),B in prepared.items():
                    result=A*B
                    for k in range(n):
                        v=result[0,k]
                        if v:
                            pending.append((key_mu,i,copy,mark,pair,word,k,str(v)))
                            contributions+=1
                if len(pending)>=4096:
                    db.executemany(stmt,pending)
                    pending.clear()
            if pending:db.executemany(stmt,pending)
        db.commit()
    assert offset==30112
    db.execute("DELETE FROM residual WHERE value='0'")
    db.commit()
    count=db.execute("SELECT count(*) FROM residual").fetchone()[0]
    db.close()
    return dict(passed=True,all_differentiated_scalar_equations_zero=count==0,
                nonzero_residual_entries=count,nonzero_premerge_contributions=contributions,
                original_variable_count=offset,candidate_columns=n,nonzero_input_kernels=used,
                witness_sha256=digest(args.witness),kernel_manifest_sha256=digest(args.kernel_manifest),
                database_sha256=digest(args.database),
                scope="Exact differentiated-scalar residual only; matter and compatibility equations not checked")

def main():
    start=monotonic_ns()
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","matrix","extra","output","witness","kernel-manifest","database","full-review"):
        p.add_argument("--"+name,required=True,type=Path)
    args=p.parse_args()
    inputs,routes,_=load(args)
    review=json.loads(args.full_review.read_text())
    assert review["passed"] and review["original_variables"]==30112
    assert review["active"]==97 and review["raw_width"]==126002
    assert review["matrix_sha256"]==digest(args.matrix)
    assert review["ghost_sha256"]==digest(args.ghost) and review["rows_sha256"]==digest(args.rows)
    receipt=apply(args,inputs,routes,types_from_extra(args.extra))
    receipt.update(matrix_sha256=digest(args.matrix),full_review_sha256=digest(args.full_review),
        source_sha256=digest(Path(__file__)),elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":main()
