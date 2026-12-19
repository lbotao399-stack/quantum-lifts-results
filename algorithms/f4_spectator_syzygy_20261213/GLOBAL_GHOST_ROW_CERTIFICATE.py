"""Full original-row certificate for every differentiated-scalar ghost factor.

No projection of a cochain. Each selected row is an original literal
equation. Every other row is reconstructed with exact rational coefficients.
All input channels, including zero factors and all coupling multiplicities,
remain in the matrix. Scalar coordinates are not changed by this operation.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys
from time import monotonic_ns,process_time_ns

from flint import fmpq_mat

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"f4_matter_extension_20261213"
sys.path.insert(0,str(OLD))
from ten_type_native import Native

def digest(p):
    return sha256(p.read_bytes()).hexdigest()

def mask(w):
    return sum(1<<a for a in w)

def q(x):
    return Fraction(str(x))

def read_all(path):
    # Stream every native factor and every coupling channel, including
    # channels for which the complete factor is zero.
    outputs=defaultdict(list)
    inputs={}
    with gzip.open(path,"rt") as f:
        assert int(f.readline())==190
        for _ in range(190):
            h=list(map(int,f.readline().split()))
            highest=tuple(h[:4]); ng,ns,count=h[4:]
            assert highest not in inputs
            inputs[highest]=(ng,ns)
            assert ng>0 or count==0
            seen=set()
            for _ in range(count):
                h=list(map(int,f.readline().split()))
                mu=tuple(h[:4]);nc,nrows=h[4:]
                assert nc>0 and mu not in seen
                seen.add(mu)
                rows={}
                for _ in range(nrows):
                    z=f.readline().split()
                    word=int(z[0]);v=tuple(map(Fraction,z[1:]))
                    assert word.bit_count()==4 and word>>52==0 and len(v)==nc*ng and any(v) and word not in rows
                    rows[word]=v
                outputs[mu].append((highest,nc,ng,rows))
        assert not f.read().strip()
    assert len(inputs)==190
    assert sum(ng>0 for ng,ns in inputs.values())==97
    assert sum(ng for ng,ns in inputs.values())==182
    assert sum(ng*ns for ng,ns in inputs.values())==30112
    return inputs,outputs

def certify(mu,entries,words,ns):
    channels=[];offsets=[]
    for label,nc,ng,rows in entries:
        offsets.append(len(channels))
        channels.extend((label,c,j) for c in range(nc) for j in range(ng))
        assert set(rows)<=set(words)
    n=len(channels);m=len(words)
    assert n and len(set(channels))==n
    index={w:i for i,w in enumerate(words)}
    raw=[[Fraction(0)]*n for _ in words]
    for (label,nc,ng,rows),offset in zip(entries,offsets):
        for w,v in rows.items():
            raw[index[w]][offset:offset+nc*ng]=v
    nonzero=[i for i,row in enumerate(raw) if any(row)]
    if nonzero:
        G=fmpq_mat([[str(x) for x in raw[i]] for i in nonzero])
        reduced,rank=G.transpose().rref()
        selected=[nonzero[next(j for j in range(len(nonzero)) if reduced[i,j])] for i in range(rank)]
        P=fmpq_mat([[str(x) for x in raw[i]] for i in selected])
        pr,rr=P.rref()
        assert rr==rank
        cols=[next(j for j in range(n) if pr[i,j]) for i in range(rank)]
        M=fmpq_mat([[str(raw[i][j]) for j in cols] for i in selected])
        det=M.det();assert det
        coefficients=fmpq_mat([[str(raw[i][j]) for j in cols] for i in nonzero])*M.inv()
        assert coefficients*P==G
        combo={i:tuple(q(coefficients[k,j]) for j in range(rank)) for k,i in enumerate(nonzero)}
    else:
        rank=0;selected=[];cols=[];det=Fraction(1);combo={}
    # Independent check uses only the original sparse dictionaries and
    # rational numbers, not the dense producer matrix multiplication.
    selected_sparse=[]
    for i in selected:
        row={}
        for (label,nc,ng,rows),offset in zip(entries,offsets):
            for j,value in enumerate(rows.get(words[i],())):
                if value: row[offset+j]=value
        selected_sparse.append(row)
    count=0
    saved=[]
    for i,w in enumerate(words):
        c=combo.get(i,())
        assert len(c)==rank or not c
        actual={}
        for (label,nc,ng,rows),offset in zip(entries,offsets):
            for j,value in enumerate(rows.get(w,())):
                if value: actual[offset+j]=value
        rebuilt={}
        for k,a in enumerate(c):
            if a:
                for j,value in selected_sparse[k].items():
                    rebuilt[j]=rebuilt.get(j,Fraction(0))+a*value
        assert {j:v for j,v in rebuilt.items() if v}==actual,(mu,w)
        if i in selected:
            assert c==tuple(Fraction(k==selected.index(i)) for k in range(rank))
        count+=len(actual)
        if any(c): saved.append([w,[[k,str(v)] for k,v in enumerate(c) if v]])
    return {"output_weight":list(mu),"literal_rows":m,"nonzero_literal_rows":len(nonzero),
            "channels":[[list(label),c,j] for label,c,j in channels],
            "scalar_factor_columns":sum(nc*ns[label][1] for label,nc,ng,rows in entries),
            "native_rank":rank,"selected_words":[words[i] for i in selected],
            "minor_columns":cols,"exact_minor_determinant":str(det),
            "original_nonzero_coefficients_checked":count,
            "row_reconstructions":saved,
            "all_literal_words":words}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all",required=True,type=Path)
    parser.add_argument("--review",required=True,type=Path)
    parser.add_argument("--certificate",required=True,type=Path)
    parser.add_argument("--receipt",required=True,type=Path)
    args=parser.parse_args();start=monotonic_ns();cpu=process_time_ns()
    review=json.loads(args.review.read_text())
    assert review["passed"] and review["input_sha256"][args.all.name]==digest(args.all)
    inputs,outputs=read_all(args.all)
    plan=json.loads((OLD/"review_global_plan.json").read_text())
    checks={tuple(x["weight"]):x for x in plan["output_checks"]}
    assert set(outputs)==set(checks) and len(outputs)==190
    native=Native()
    labels=[native.labels((a,)) for a in range(52)]
    # Enumerate the complete native exterior fourth power, not only
    # coordinates present in the factor archive.
    words={mu:[] for mu in outputs}
    count=0
    for w in combinations(range(52),4):
        weight=tuple(sum(labels[a][k] for a in w)+(2 if k==2 else 0) for k in range(4))
        if weight in words: words[weight].append(mask(w))
        count+=1
    assert count==270725
    records=[]
    with gzip.open(args.certificate,"wt",encoding="utf-8") as f:
        for mu in sorted(outputs):
            z=sorted(outputs[mu],key=lambda x:x[0]);p=checks[mu]
            assert len(words[mu])==p["complete_exterior_four_weight_space"]
            assert len(z)==p["input_types"] and sum(e[1] for e in z)==p["adjoint_coupling_multiplicities"]
            out=certify(mu,z,sorted(words[mu]),inputs)
            assert out["scalar_factor_columns"]==p["scalar_factor_columns"]
            f.write(json.dumps(out,separators=(",",":"))+"\n")
            record={k:v for k,v in out.items() if k not in ("channels","selected_words","minor_columns","row_reconstructions","all_literal_words","exact_minor_determinant")}
            record["ghost_channels"]=len(out["channels"])
            records.append(record)
            print(json.dumps(record),flush=True)
    full=sum(x["literal_rows"]*x["scalar_factor_columns"] for x in records)
    reduced=sum(x["native_rank"]*x["scalar_factor_columns"] for x in records)
    receipt={"passed":True,"scope":"Exact original-row reconstruction on all 190 ghost outputs. No scalar solve or differential rank.",
             "all_output_labels":190,"all_exterior_four_words_enumerated":count,
             "all_literal_ghost_rows":sum(x["literal_rows"] for x in records),
             "all_selected_ghost_rows":sum(x["native_rank"] for x in records),
             "all_ghost_channels":sum(x["ghost_channels"] for x in records),
             "all_native_coefficients_checked":sum(x["original_nonzero_coefficients_checked"] for x in records),
             "full_ghost_row_times_scalar_factor_column_count":full,
             "selected_ghost_row_times_scalar_factor_column_count":reduced,
             "records":records,"input_sha256":digest(args.all),"review_sha256":digest(args.review),
             "certificate_sha256":digest(args.certificate),"source_sha256":digest(Path(__file__)),
             "elapsed_nanoseconds":monotonic_ns()-start,"cpu_nanoseconds":process_time_ns()-cpu,"score_credit":0}
    args.receipt.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="records"}),flush=True)

if __name__=="__main__":
    main()
