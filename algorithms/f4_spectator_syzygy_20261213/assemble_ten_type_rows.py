"""Assemble the complete output 1006 in all 1117 original coordinates.
All selected raw equations are literal original equations, previously
certified to span the raw rows. No variable is suppressed. Keep the
resulting equations for the global matter/compatibility solve.
"""
import argparse,gzip,json,sys
from pathlib import Path
from math import lcm,gcd
from hashlib import sha256
from flint import fmpq_mat,fmpz_mat,nmod_mat
from global_coupled_apply import archive_files,check_plan,kernel_data,q

if hasattr(sys,"set_int_max_str_digits"): sys.set_int_max_str_digits(0)
TYPES={
 "0006":(296,37,2), "0008":(11,2,1), "0015":(496,44,1),
 "0024":(391,39,3), "0104":(1276,118,1), "1014":(1063,100,3),
 "1015":(181,16,1), "1104":(482,51,2), "2004":(979,113,3), "2006":(33,5,1)}
GHOST={
 "0006":(-1224,441), "0008":(1,), "0015":(-36,),
 "0024":(2916,1467,-10647), # replaced below by exact common-denominator values
 "0104":(-216,), "1014":(-341355,15645,465885),
 "1015":(-21,), "1104":(-210,-118),
 "2004":(373171750,-245243460,-139997060), "2006":(-1,)}
# 1925/275 = 7, not an independent normalization of the original equation.
GHOST["0024"]=(2916,1467,-1521*7)
OLD={"0006","0008","0015","0024"}
def digest(path): return sha256(path.read_bytes()).hexdigest()
def primitive(row):
    # Exact nonzero row rescaling only, with all columns retained.
    den=lcm(*(int(x.denominator) for x in row))
    v=[int(x.numerator)*(den//int(x.denominator)) for x in row]
    g=gcd(*v)
    return [x//g for x in v] if g else v

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("archive","fresh","raw","raw-receipt","output"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=False)
    archived=archive_files(a.archive)
    raw_receipt=json.loads(a.raw_receipt.read_text())
    assert raw_receipt["passed"] and raw_receipt["output"]==[1,0,0,6]
    assert raw_receipt["equations_sha256"]==digest(a.raw)
    groups=[json.loads(x) for x in gzip.open(a.raw,"rt")]
    assert len(groups)==41 and len({g["spectator_index"] for g in groups})==41
    assert sum(g["copies"]*len(g["original_row_labels"]) for g in groups)==2163
    assert sum(g["copies"]*len(g["selected_literal_rows"]) for g in groups)==569
    assert sum(g["reconstruction_checks"] for g in groups)==398199
    plans={k:[] for k in TYPES}
    for g in groups:
        assert g["output"]==[1,0,0,6]
        for s in g["incident_inputs"]:
            k="".join(map(str,s["label"]))
            width,ns,ng=TYPES[k]
            assert (s["raw_width"],s["scalar_copies"],s["ghost_columns"])==(width,ns,ng)
            plans[k].append((g["spectator_index"],tuple(g["spectator"]),g["copies"],s["raw_offset"],s["seed_count"]))
    K={};offset={};cur=0;kernel_pins={}
    for k,(width,ns,ng) in TYPES.items():
        pp=sorted(plans[k]);assert pp and sum(c*d for _,_,c,_,d in pp)==width
        assert [o for _,_,_,o,_ in pp]==[sum(c*d for _,_,c,_,d in pp[:j]) for j in range(len(pp))]
        def read(n):
            return archived["inputs/"+k+"/"+n] if k in OLD else (a.fresh/k/n).read_bytes()
        check_plan(read("plans.txt"),pp,width,ns)
        K[k]=kernel_data(read("kernel.txt"),pp,width,ns)
        kr=json.loads(read("kernel-receipt.json"))
        assert kr["passed"] and kr["columns"]==width and kr["candidate_kernel_columns"]==ns
        assert kr["rational_selected_rank"]==width-ns
        assert sha256(read("selected.txt")).hexdigest()==kr["selected_sha256"]
        assert sha256(read("kernel.txt")).hexdigest()==kr["kernel_sha256"]
        selected=read("selected.txt").decode().splitlines()
        assert list(map(int,selected[0].split()))==[width,width-ns,ns]
        assert len(selected)==width-ns+1
        transfer=fmpq_mat([line.split()[3:] for line in selected[1:]])
        zero=transfer*K[k]
        assert all(not v for v in zero.entries())
        free=kr["free_coordinates"]
        scales=list(map(int,kr["positive_independence_minor"]))
        assert len(free)==len(set(free))==len(scales)==ns and all(s>0 for s in scales)
        assert all(K[k][free[i],j]==(scales[i] if i==j else 0) for i in range(ns) for j in range(ns))
        offset[k]=cur;cur+=ns*ng
        kernel_pins[k]=kr["kernel_sha256"]
    assert cur==1117
    rows=[];keys=[]
    for g in groups:
        n=len(g["selected_literal_rows"]);c=g["copies"]
        if not n: continue
        A=fmpq_mat(n,g["raw_columns"])
        for i,(key,entries) in enumerate(g["selected_literal_rows"]):
            assert list(key) in g["original_row_labels"]
            seen=set()
            for j,v in entries:
                assert 0<=j<g["raw_columns"] and j not in seen
                seen.add(j);A[i,j]=q(v)
        for t in range(c):
            B=fmpq_mat(n,1117)
            for s in g["incident_inputs"]:
                k="".join(map(str,s["label"]));width,ns,ng=TYPES[k]
                d=s["seed_count"];o=s["raw_offset"];b=s["column_offset"]
                S=fmpq_mat([[K[k][o+h*c+t,j] for j in range(ns)] for h in range(d)])
                for ghost in range(ng):
                    C=fmpq_mat([[A[i,b+h*ng+ghost] for h in range(d)] for i in range(n)])
                    D=C*S
                    for i in range(n):
                        for j in range(ns):
                            B[i,offset[k]+j*ng+ghost]=D[i,j]
            for i,(key,_) in enumerate(g["selected_literal_rows"]):
                rows.append(primitive([B[i,j] for j in range(1117)]))
                keys.append([g["spectator_index"],t,key])
    assert len(rows)==569 and len({json.dumps(k) for k in keys})==569
    # Verify all 592 explicit, independent ghost null directions directly
    # on the actual assembled equations, in their original coordinates.
    checks=0;null_count=0
    for k,(_,ns,ng) in TYPES.items():
        g=GHOST[k];assert len(g)==ng and g[0]
        for j in range(ns):
            b=offset[k]+j*ng
            for t in range(1,ng):
                assert all(-g[t]*row[b]+g[0]*row[b+t]==0 for row in rows),(k,j,t)
                checks+=len(rows);null_count+=1
    assert null_count==592
    with gzip.open(a.output/"literal-equations.jsonl.gz","wt",compresslevel=3) as out:
        for key,row in zip(keys,rows):out.write(json.dumps([key,[[j,str(v)] for j,v in enumerate(row) if v]],separators=(",",":"))+"\n")
    # Lower bounds at two distinct primes, followed by exact upper/lower
    # rank if the certified ghost upper bound is not attained.
    ranks={}
    for prime in (1009,1048571,1000003):
        M=nmod_mat([[v%prime for v in row] for row in rows],prime)
        ranks[str(prime)]=M.rank()
    lower=max(ranks.values());assert lower<=525
    exact=525 if lower==525 else fmpz_mat(rows).rank()
    assert lower<=exact<=525
    # Preserve the full original equation system even when the rank is
    # known. Its complete homogeneous kernel is specified by these rows,
    # not by the 592 explicit directions unless exact rank is 525.
    receipt=dict(passed=True,output=[1,0,0,6],original_variables=1117,
        raw_original_equations=2163,raw_selected_equations=569,
        rational_rank=exact,modular_ranks=ranks,full_homogeneous_dimension=1117-exact,
        ghost_directions_verified=null_count,ghost_exact_checks=checks,
        kernel_pins=kernel_pins,raw_sha256=digest(a.raw),
        equations_sha256=digest(a.output/"literal-equations.jsonl.gz"),
        scope="Complete fixed-output differentiated-scalar equation; no matter or global augmented membership",score_credit=0)
    (a.output/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)
if __name__=="__main__": main()
