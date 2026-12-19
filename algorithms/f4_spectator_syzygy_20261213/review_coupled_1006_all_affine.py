"""Independent integer check of the full shared-old multi-copy affine assembly.
No import of the producer or FLINT. Rebuild each row from authenticated
original scalar and local bridge data, verify full rational kernel
witnesses, and independently establish both rank lower bounds modulo p.
"""
import argparse,gzip,hashlib,json,math,subprocess,tempfile,zipfile,sys
from fractions import Fraction as Q
from pathlib import Path
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
TYPES=[("0006",37,2),("0008",2,1),("0015",44,1),("0024",39,3),("0104",118,1),("1014",100,3),("1015",16,1),("1104",51,2),("2004",113,3),("2006",5,1)]
def read(root,pin,name):
    p=root/(str(pin["artifact"])+".zip")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==pin["sha256"]
    with zipfile.ZipFile(p) as z:
        ns=[x for x in z.namelist() if x.split("/")[-1]==name]
        assert len(ns)==1
        return z.read(ns[0])
def integral(row):
    den=math.lcm(*(v.denominator for v in row.values()))
    return {i:int(v*den) for i,v in row.items() if v},den
def rational_rank(A):
    B=[list(map(Q,row)) for row in A]
    r=0
    for j in range(len(B[0]) if B else 0):
        i=next((i for i in range(r,len(B)) if B[i][j]),None)
        if i is None:continue
        B[i],B[r]=B[r],B[i];a=B[r][j];B[r]=[v/a for v in B[r]]
        for k in range(r+1,len(B)):
            a=B[k][j]
            if a:B[k]=[v-a*w for v,w in zip(B[k],B[r])]
        r+=1
    return r
def rank(exe,rows,n,p):
    z=subprocess.Popen([str(exe)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    with z.stdin as f:
        f.write(f"{len(rows)} {n} {p}\n")
        for row in rows:
            r=[(j,v%p) for j,v in sorted(row.items()) if j<n and v%p]
            f.write(str(len(r))+" "+" ".join(f"{j} {v}" for j,v in r)+"\n")
    with z.stdout as f:out=list(map(int,f.read().split()))
    assert z.wait()==0
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path,required=True);p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--certificate",type=Path,required=True);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    spec=json.loads(a.manifest.read_text());rec=json.loads(a.certificate.read_text())
    assert rec["archive_pins"]==spec and rec["original_coordinate_order"]==[list(x) for x in TYPES]
    n=1117+rec["auxiliary_coordinates"];rows=[]
    raw=read(a.archives,spec["scalar"],"literal-equations.jsonl.gz")
    assert hashlib.sha256(raw).hexdigest()=="cdf513e1528c18d234d1d206cfbff6f8c35fe583656694619d1d92a64135cd45"
    for l in gzip.decompress(raw).splitlines():
        key,terms=json.loads(l);r={i:Q(v) for i,v in terms}
        assert len(r)==len(terms) and all(0<=i<1117 for i in r);rows.append(r)
    assert len(rows)==569
    gram={r["label"]:r["complete_gram"] for r in json.loads((HERE/"full-ghost-weight-transport-receipt.json").read_text())["records"]}
    fam=json.loads((HERE/"actual-old-affine-family.json").read_text())
    old=[fam["particular_for_ratio"],*fam["old_homogeneous_basis"]]
    assert rational_rank(old)==3
    offsets={};i=0
    for label,ns,ng in TYPES:offsets[label]=(i,ns,ng);i+=ns*ng
    assert i==1117
    j=1117;seen=set()
    for spec1,lay in zip(spec["columns"],rec["local_layout"],strict=True):
        label,col=spec1["label"],spec1["column"];assert (label,col) not in seen;seen.add((label,col))
        off,ns,ng=offsets[label]
        assert [lay[k] for k in ("label","column","native_offset","scalar_copies","ghost_copies")]==[label,col,off,ns,ng]
        paired=spec1["kind"]=="paired"
        assert lay["paired_input"]==paired
        b=json.loads(read(a.archives,spec1,"bridge-receipt.json" if paired else "contracted-bridge-receipt.json"))
        assert b["terminal"]==list(map(int,label)) and b["scalar_coordinates"]==ns
        if paired:
            assert ng==1 and col==0 and b["status"]=="complete_single_ghost_coordinate_bridge"
            H=b["homogeneous_paired_columns"];P=b["old_particular_paired_columns"];G=[Q(1)]
        else:
            assert b["status"]=="complete_contracted_ghost_column_bridge" and b["ghost_column"]==col and b["complete_ghost_columns"]==ng
            H=b["homogeneous_contracted_columns"];P=b["old_particular_contracted_columns"];G=list(map(Q,gram[label][col]))
        B=b["old_admissible_basis"];h=b["homogeneous_dimension"];r=b["old_rank"]
        assert rational_rank(B)==r and rational_rank(H)==h
        assert lay["homogeneous_offset"]==j and lay["homogeneous_dimension"]==h
        assert lay["local_old_offset"]==j+h and lay["local_old_dimension"]==r
        for k in range(ns):
            row={off+k*ng+l:v for l,v in enumerate(G) if v}
            for l,v in enumerate(H[k]):
                if Q(v):row[j+l]=-Q(v)
            for l,v in enumerate(P[k]):
                if Q(v):row[j+h+l]=-Q(v)
            rows.append(row)
        for k in range(5):
            row={j+h+l:Q(v) for l,v in enumerate(B[k]) if Q(v)}
            for l in range(3):
                if Q(old[l][k]):row[n+l]=-Q(old[l][k])
            rows.append(row)
        j+=h+r
    assert j==n and sorted(seen)==[tuple(x) for x in rec["complete_matter_columns"]]
    wanted={(label,j) for label,ns,ng in TYPES for j in range(ng)}
    assert rec["full_incident_matter_complete"]==(seen==wanted)
    assert sorted(wanted-seen)==[tuple(x) for x in rec["missing_matter_columns"]]
    R=[integral(r)[0] for r in rows];r=rec["rank"]
    J=rec["homogeneous_pivot_coordinates"];F=rec["homogeneous_free_coordinates"]
    assert len(J)==r and len(F)==n-r and sorted(J+F)==list(range(n))
    U=rec["homogeneous_pivot_coefficients"];assert len(U)==r and all(len(v)==n-r for v in U)
    def check(v):
        V,den=integral(v);assert den>0
        assert all(sum(row.get(k,0)*x for k,x in V.items())==0 for row in R)
    for i,f in enumerate(F):
        v={J[k]:Q(U[k][i]) for k in range(r) if Q(U[k][i])};v[f]=Q(1);check(v)
    V=rec["old_parameter_basis"];assert len(V)==3
    d=len(V[0]);assert all(len(x)==d for x in V) and rational_rank(V)==d
    W=rec["witnesses"];assert len(W)==n and all(len(x)==d for x in W)
    for i in range(d):
        v={k:Q(W[k][i]) for k in range(n) if Q(W[k][i])}
        for k in range(3):
            if Q(V[k][i]):v[n+k]=Q(V[k][i])
        check(v)
    c=rec["exact_old_constraint_rank"];assert d==3-c
    assert rec["prescribed_nonzero_scale_possible"]==any(Q(x) for x in V[0])
    assert rec["all_three_old_directions_admissible"]==(c==0)
    # Two independent complete modular ranks, not a modular upper bound:
    # the exact independent homogeneous and old-parametric vectors above
    # already supply the matching rational upper bounds.
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/"rank";subprocess.run(["g++","-std=c++17","-O2",str(HERE/"ward_incidence_rank.cpp"),"-o",str(exe)],check=True)
        p=1000037;fixed=rank(exe,R,n,p);aug=rank(exe,R,n+3,p)
        assert fixed[0]==r and aug[0]==r+c
    out={"passed":True,"original_native_coordinates":1117,"auxiliary_coordinates":n-1117,
         "old_parameter_coordinates":3,"rows":len(R),"fixed_rank":r,"augmented_rank":r+c,
         "fixed_old_homogeneous_dimension":n-r,"admissible_old_dimension":d,
         "independent_prime":p,"modular_fixed_rank_receipt":fixed,"modular_augmented_rank_receipt":aug,
         "exact_integer_homogeneous_residuals":len(R)*(n-r),"exact_integer_old_parametric_residuals":len(R)*d,
         "full_incident_matter_complete":seen==wanted,"shared_inputs":"same authenticated native scalar and bridge archives, independently assembled exact integer equations","score_credit":0}
    a.output.write_text(json.dumps(out,indent=2)+"\n");print(json.dumps(out,indent=2),flush=True)
if __name__=="__main__":main()
