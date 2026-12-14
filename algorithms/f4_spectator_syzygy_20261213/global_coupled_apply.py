"""Exact verification of the global coupled differentiated-scalar equations.

Candidate columns are specified in the entire original 30112-coordinate
domain. No projected cochains are used. The native kernel files must
have the exact raw seed/copy order used by the producer. Contributions
from different input types are added before testing a residual.

The separate archive-control mode compares the full paired coefficients
on the four existing complete scalar types against their archived
marked tensors. Its scope is not the entire operator.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import gzip
import json
import sqlite3
import tarfile
from hashlib import sha256
from time import monotonic_ns

from flint import fmpq, fmpq_mat
from global_raw_coupled_review import digest,load

ARCHIVE_SHA="2a50871ce27834668f941347e3e7e943461d682baea7fd4e8edb203764ad2ac3"
MANIFEST_SHA="774f2e1d9dadc134b18db6a3455121acf927bca6bca332269675853ba764f2be"
CONTROL_LABELS={(0,0,0,6),(0,0,0,8),(0,0,1,5),(0,0,2,4)}
CONTROL_OUTPUT=(1,0,0,6)

def q(value):
    return fmpq(str(value))

def labelstr(label):
    return "".join(map(str,label))

def kernel_data(data,plans,width,ns):
    lines=data.decode().splitlines()
    assert list(map(int,lines[0].split()))==[width,ns]
    rows=[line.split() for line in lines[1:]]
    assert len(rows)==width and all(len(row)==ns for row in rows)
    return fmpq_mat(rows)

def check_plan(data,plans,width,ns):
    lines=data.decode().splitlines()
    assert list(map(int,lines[0].split()))==[len(plans),width,ns]
    # The compact producer uses the index in all 53 spectator types.
    # The archived plan indexes only its nonzero highest seed types.
    # Compare counts, offsets and the actual spectator labels separately.
    assert len(lines)==len(plans)+1
    for j,((i,spectator,copies,offset,dim),line) in enumerate(zip(plans,lines[1:])):
        assert line.split()==[str(j),labelstr(spectator),str(copies),str(dim),str(offset),str(copies*dim)]

def archive_files(path):
    assert digest(path)==ARCHIVE_SHA
    with tarfile.open(path,"r:gz") as tar:
        manifest_data=tar.extractfile("MANIFEST.json").read()
        assert sha256(manifest_data).hexdigest()==MANIFEST_SHA
        manifest=json.loads(manifest_data)
        assert set(tar.getnames())==set(manifest["bundled_files"])|{"MANIFEST.json"}
        saved={}
        for name,record in manifest["bundled_files"].items():
            data=tar.extractfile(name).read()
            assert len(data)==record["bytes"] and sha256(data).hexdigest()==record["sha256"]
            if name.startswith("inputs/"):
                saved[name]=data
        return saved

def archive_marked(data,ns):
    lines=data.decode().splitlines()
    n,rows=map(int,lines[0].split())
    assert n==ns and len(lines)==rows+1
    out={}
    for line in lines[1:]:
        s=line.split()
        assert len(s)==4+ns
        key=tuple(map(int,s[:4]))
        assert key not in out
        value=tuple(map(q,s[4:]))
        assert any(value)
        out[key]=value
    return out

def raw_blocks(path,inputs,routes,types):
    # Yield a complete input header, and then its literal block stream.
    # All dimensions and labels are authenticated against the ghost archive.
    with gzip.open(path,"rt") as f:
        assert int(f.readline())==190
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
                                assert len(s)==3+dim*ng
                                mark,pair,word=map(int,s[:3])
                                assert 0<=mark<52 and pair.bit_count()==2 and pair>>52==0 and word in ghost
                                yield mark,pair,word,tuple(map(q,s[3:]))
                        yield mu,plan,ghost,rows()
            yield label,ng,ns,width,plans,blocks()
        assert not f.read().strip()

def types_from_extra(path):
    values=list(map(int,path.read_text().split()))
    assert values[120]==53 and len(values)==121+5*53
    types=[(tuple(values[121+5*i:125+5*i]),values[125+5*i]) for i in range(53)]
    assert sum(copies for _,copies in types)==202
    return types

def control(args,inputs,routes,types):
    archived=archive_files(args.archive)
    compared_rows=0;compared_coefficients=0;completed=[]
    for label,ng,ns,width,plans,blocks in raw_blocks(args.matrix,inputs,routes,types):
        wanted=label in CONTROL_LABELS
        if wanted:
            prefix="inputs/"+labelstr(label)+"/"
            check_plan(archived[prefix+"plans.txt"],plans,width,ns)
            K=kernel_data(archived[prefix+"kernel.txt"],plans,width,ns)
            expected=archive_marked(archived[prefix+"marked-factored.txt"],ns)
            assert routes[label][CONTROL_OUTPUT][0]==1
            ghosts=routes[label][CONTROL_OUTPUT][1]
            assert len(ghosts)==1
            word,g=next(iter(ghosts.items()))
            assert len(g)==ng
            G=tuple(map(q,g))
            seen=set()
        for mu,plan,ghost,rows in blocks:
            if not wanted or mu!=CONTROL_OUTPUT:
                for _ in rows:pass
                continue
            i,spectator,copies,offset,dim=plan
            assert set(ghost)=={word}
            for mark,pair,w,values in rows:
                assert w==word
                A=fmpq_mat([[values[h*ng+j] for j in range(ng)] for h in range(dim)])
                for copy in range(copies):
                    B=fmpq_mat([[K[offset+h*copies+copy,s] for h in range(dim)] for s in range(ns)])
                    M=B*A
                    actual=tuple(M[s,j] for s in range(ns) for j in range(ng))
                    key=i,copy,mark,pair
                    assert key not in seen
                    seen.add(key)
                    target=expected.get(key,(q(0),)*ns)
                    reference=tuple(a*b for a in target for b in G)
                    assert actual==reference,(label,key)
                    compared_rows+=1;compared_coefficients+=ns*ng
        if wanted:
            # A missing raw row represents zero. Verify every nonzero
            # archived marked coefficient was actually encountered.
            assert set(expected)<=seen
            completed.append(label)
    assert set(completed)==CONTROL_LABELS
    return dict(passed=True,scope="Four complete archived scalar types at the fixed output, coefficient-level comparison",
                completed_inputs=completed,scalar_copies=122,paired_coefficients=compared_coefficients,
                literal_rows=compared_rows,archive_sha256=ARCHIVE_SHA)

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
    for label,ng,ns,width,plans,blocks in raw_blocks(args.matrix,inputs,routes,types):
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
            pending=[]
            for mark,pair,word,a in rows:
                for copy in range(copies):
                    for k in range(n):
                        v=sum((a[h*ng+j]*raw[off+h*copies+copy,j*n+k]
                               for h in range(dim) for j in range(ng)),q(0))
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
    p.add_argument("mode",choices=("control","apply"))
    for name in ("ghost","rows","matrix","extra","output"):
        p.add_argument("--"+name,required=True,type=Path)
    for name in ("archive","witness","kernel-manifest","database","full-review"):
        p.add_argument("--"+name,type=Path)
    args=p.parse_args()
    inputs,routes,_=load(args)
    types=types_from_extra(args.extra)
    if args.mode=="control":
        receipt=control(args,inputs,routes,types)
    else:
        # The complete independent raw-map replay is mandatory for an
        # accepted full residual. A control-only receipt cannot substitute.
        review=json.loads(args.full_review.read_text())
        assert review["passed"] and review["control"] is None
        assert review["matrix_sha256"]==digest(args.matrix)
        receipt=apply(args,inputs,routes,types)
        receipt["raw_full_review_sha256"]=digest(args.full_review)
    receipt.update(matrix_sha256=digest(args.matrix),source_sha256=digest(Path(__file__)),
                   elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)

if __name__=="__main__":main()
