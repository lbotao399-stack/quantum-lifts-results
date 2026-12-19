"""Complete coupled raw row equations for each output/spectator type.

No scalar copy, ghost coupling, original input type or homogeneous variable
is projected out. The selected rows are literal original equations and
their span is certified over Q. Transfer, matter, and the two old
compatibility rows must still be imposed in the global solve.
"""
import argparse
from collections import defaultdict
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
from time import monotonic_ns

from flint import fmpq_mat
from global_coupled_apply import q, types_from_extra
from global_raw_coupled_review import load, digest
from factored_shard_combine import GLOBAL, MATRIX, GHOST, ROWS

def labelstr(label):
    return "".join(map(str,label))

def stage(args,inputs,routes,types,chosen):
    # Read the entire authenticated archive once. Retain every block and
    # every input route for each chosen output; no candidate-dependent
    # selection. Each spectator copy has the same raw row coefficients.
    counts=defaultdict(int)
    widths={}
    with ExitStack() as stack, gzip.open(args.matrix,"rt") as f:
        writers={mu:stack.enter_context(gzip.open(args.work/(labelstr(mu)+".stage.gz"),"wt",compresslevel=1)) for mu in chosen}
        assert f.readline().split()==["F4_FACTORED_V1","190"]
        for label,(ng,ns) in sorted(inputs.items()):
            rs=routes.get(label,{})
            line=f.readline().split()
            assert line[:1]==["I"] and list(map(int,line[1:8]))==[*label,ng,ns,len(rs)]
            width,nplans=map(int,line[8:])
            widths[label]=width
            plans=[];offset=0
            for _ in range(nplans):
                kind,i,copies,off,dim=f.readline().split()
                i,copies,off,dim=map(int,(i,copies,off,dim))
                assert kind=="P" and 0<=i<len(types) and off==offset and dim>0
                assert not plans or plans[-1][0]<i
                assert copies==types[i][1]
                plans.append((i,copies,off,dim))
                offset+=copies*dim
            assert offset==width and (ng>0 or not plans)
            for mu,(nc,ghost) in sorted(rs.items()):
                assert f.readline().split()==["R",*map(str,mu),str(nc),str(len(ghost))]
                for word in sorted(ghost):
                    assert f.readline().split()==["G",str(word)]
                if not ghost:
                    continue
                writer=writers.get(mu)
                for i,copies,off,dim in plans:
                    line=f.readline().split()
                    assert line[:2]==["S",str(i)] and len(line)==3
                    n=int(line[2])
                    counts[mu]+=n
                    if writer:
                        writer.write(json.dumps([label,ng,ns,width,i,copies,off,dim,nc,n])+"\n")
                    for _ in range(n):
                        line=f.readline()
                        assert line
                        if writer:
                            assert len(line.split())==2+dim*nc
                            writer.write(line)
        assert not f.read().strip()
    assert sum(widths.values())==126002
    assert sum(counts.values())==6818346
    return counts

def pivot_columns(R,rank):
    pivots=[]
    for i in range(rank):
        j=next(j for j in range(R.ncols()) if R[i,j])
        assert R[i,j]==1 and (not pivots or j>pivots[-1])
        pivots.append(j)
    return pivots

def independent_rows(M):
    # Exact row selection. The returned equations are *original* rows,
    # not chosen coordinates of a cochain. Independently prove the
    # upper and lower rank by reconstructing every row and checking a
    # rational nonsingular minor of the selected literal rows.
    nr,nc=M.nrows(),M.ncols()
    if nr==0 or nc==0:
        return [],[],fmpq_mat(0,nc),q(1),nr*nc
    T,rank=M.transpose().rref()
    selected=pivot_columns(T,rank)
    del T
    if rank==0:
        assert all(not M[i,j] for i in range(nr) for j in range(nc))
        return selected,[],fmpq_mat(0,nc),q(1),nr*nc
    B=fmpq_mat([[M[i,j] for j in range(nc)] for i in selected])
    R,r=B.rref()
    assert r==rank
    pivots=pivot_columns(R,rank)
    del R
    minor=fmpq_mat([[B[i,j] for j in pivots] for i in range(rank)])
    det=minor.det()
    assert det
    inverse=minor.inv()
    for lo in range(0,nr,128):
        hi=min(lo+128,nr)
        coeff=fmpq_mat([[M[i,j] for j in pivots] for i in range(lo,hi)])*inverse
        reconstructed=coeff*B
        assert reconstructed==fmpq_mat([[M[i,j] for j in range(nc)] for i in range(lo,hi)])
    return selected,pivots,B,det,nr*nc

def output_equations(args,mu,routes,types,expected):
    # Full row key is (spectator type, copy, mark, exterior pair, ghost
    # word). The copy index repeats the same independent raw equation
    # on distinct raw variables, with its original coordinate offset.
    groups=defaultdict(dict);factor_rows=0
    path=args.work/(labelstr(mu)+".stage.gz")
    with gzip.open(path,"rt") as f:
        for line in f:
            label,ng,ns,width,i,copies,off,dim,nc,n=json.loads(line)
            label=tuple(label)
            assert copies==types[i][1] and label not in groups[i]
            expected_nc,ghost=routes[label][mu]
            assert nc==expected_nc and ghost
            A={}
            for _ in range(n):
                v=f.readline().split()
                assert len(v)==2+dim*nc
                key=tuple(map(int,v[:2]))
                assert key not in A and 0<=key[0]<52 and key[1].bit_count()==2 and key[1]>>52==0
                A[key]=tuple(map(q,v[2:]))
                assert any(A[key])
            groups[i][label]=(ng,ns,width,off,dim,nc,ghost,A)
            factor_rows+=n
    assert factor_rows==expected
    records=[];total_equations=total_selected=total_compared=0
    dest=args.output/(labelstr(mu)+".equations.jsonl.gz")
    # Completed output packet contains actual independent literal rows,
    # original row labels, all incident columns, and exact minor.
    with gzip.open(dest,"wt",compresslevel=3) as out:
        for i,entries in sorted(groups.items()):
            copies=types[i][1]
            specs=[];columns=0
            keys=sorted({(mark,pair,word) for ng,ns,width,off,dim,nc,ghost,A in entries.values()
                          for mark,pair in A for word in ghost})
            index={key:j for j,key in enumerate(keys)}
            for label,(ng,ns,width,off,dim,nc,ghost,A) in sorted(entries.items()):
                specs.append(dict(label=label,ghost_columns=ng,scalar_copies=ns,raw_width=width,
                                  raw_offset=off,seed_count=dim,column_offset=columns))
                columns+=dim*ng
            M=fmpq_mat(len(keys),columns)
            # Product of complete scalar and ghost factors, including
            # all coupling copies. Different input types write into
            # distinct original variable columns of the same row.
            for spec in specs:
                label=tuple(spec["label"]);base=spec["column_offset"]
                ng,ns,width,off,dim,nc,ghost,A=entries[label]
                marks=sorted(A)
                if not marks:
                    continue
                # Use a full coupling-by-(seed,ghost) contraction.
                # Matrix multiplication here is independent of the
                # native producer's coefficient loop.
                for word,g in sorted(ghost.items()):
                    G=fmpq_mat([[q(g[c*ng+j]) for j in range(ng)] for c in range(nc)])
                    for lo in range(0,len(marks),128):
                        batch=marks[lo:lo+128]
                        S=fmpq_mat([[a for a in A[k]] for k in batch])
                        # Each stored row is coupling-major. Reorder
                        # to one row for each (marked word,seed).
                        H=fmpq_mat([[S[b,c*dim+h] for c in range(nc)]
                                     for b in range(len(batch)) for h in range(dim)])
                        P=H*G
                        for b,(mark,pair) in enumerate(batch):
                            row=index[mark,pair,word]
                            for h in range(dim):
                                for j in range(ng):
                                    M[row,base+h*ng+j]=P[b*dim+h,j]
            selected,pivots,B,det,checked=independent_rows(M)
            rows=[]
            for k,row in enumerate(selected):
                rows.append([keys[row],[[j,str(B[k,j])] for j in range(columns) if B[k,j]]])
            record=dict(output=mu,spectator_index=i,spectator=types[i][0],copies=copies,
                        raw_columns=columns,incident_inputs=specs,original_row_labels=keys,
                        selected_literal_rows=rows,minor_columns=pivots,minor_determinant=str(det),
                        reconstruction_checks=checked)
            out.write(json.dumps(record,separators=(",",":"))+"\n")
            total_equations+=len(keys)*copies
            total_selected+=len(selected)*copies
            total_compared+=checked
            records.append(dict(spectator=i,copies=copies,rows=len(keys),columns=columns,
                                independent_rows=len(selected),minor_determinant=str(det)))
            print(json.dumps(dict(output=mu,**records[-1])),flush=True)
    return dict(output=mu,passed=True,factor_rows=factor_rows,original_equations=total_equations,
                independent_literal_equations=total_selected,reconstruction_checks=total_compared,
                spectator_records=records,equations_sha256=digest(dest))

def main():
    start=monotonic_ns()
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ghost","rows","matrix","extra","full-review","work","output"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--shard",type=int,choices=range(4))
    p.add_argument("--control",nargs=4,type=int,action="append")
    args=p.parse_args()
    assert (args.shard is None)!=(args.control is None)
    review=json.loads(args.full_review.read_text())
    assert review["passed"] and all(review[k]==n for k,n in GLOBAL.items())
    assert review["independent_rows"]==6818346 and review["matrix_sha256"]==MATRIX
    assert digest(args.matrix)==MATRIX and digest(args.ghost)==GHOST and digest(args.rows)==ROWS
    assert digest(args.extra)==review["extra_sha256"]
    inputs,routes,_=load(args)
    types=types_from_extra(args.extra)
    all_outputs=sorted({mu for rs in routes.values() for mu,(nc,g) in rs.items() if g})
    assert len(all_outputs)==72
    chosen=all_outputs[args.shard::4] if args.shard is not None else sorted(set(map(tuple,args.control)))
    assert chosen and set(chosen)<=set(all_outputs)
    # Decide the complete ten-type equation early, not a single input pilot.
    chosen=sorted(chosen,key=lambda mu:(mu!=(1,0,0,6),mu!=(0,0,0,7),mu))
    args.work.mkdir(parents=True,exist_ok=False)
    args.output.mkdir(parents=True,exist_ok=False)
    counts=stage(args,inputs,routes,types,chosen)
    assert set(counts)<=set(all_outputs)
    receipts=[]
    for mu in chosen:
        rec=output_equations(args,mu,routes,types,counts[mu])
        receipts.append(rec)
        (args.output/(labelstr(mu)+".receipt.json")).write_text(json.dumps(rec,indent=2)+"\n")
    result=dict(passed=True,scope="Complete raw differentiated-scalar row equations for registered outputs; transfer and matter not solved",
                shard=args.shard,outputs=chosen,all_output_labels=all_outputs,
                output_receipts=[dict(output=v["output"],factor_rows=v["factor_rows"],equations_sha256=v["equations_sha256"]) for v in receipts],
                matrix_sha256=MATRIX,full_review_sha256=digest(args.full_review),
                source_sha256=digest(Path(__file__)),elapsed_nanoseconds=monotonic_ns()-start,score_credit=0)
    (args.output/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result),flush=True)

if __name__=="__main__":
    main()
