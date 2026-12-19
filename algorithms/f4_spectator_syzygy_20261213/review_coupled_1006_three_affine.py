"""Independent integer verification of the complete three-matter affine certificate.
Uses the archived original coefficients, no FLINT or producer imports.
"""
import sys,json,gzip,zipfile,hashlib,math
from fractions import Fraction
from pathlib import Path
sys.set_int_max_str_digits(0)
root=Path(sys.argv[1])
pins={
    16875687754:"3d5b55a213c0f9d8250f0c886dd669593de3d11186e706f4ce2cfb76a87dd0be",
    17017014463:"5404a6aa4464a02aef471b310cc46362e3f15e78c00861a3e6f0dd725285fc3a",
    17017932447:"2a0b42537d1d1b69665e5b0b00f1b185f95a5c814b6095acf135f18e1269a5c2",
    17077518177:"a17d091edd64ae9eb82355c534a7c0cf36ab0cd10c6356380dd49aeb5f1d99cd",
    17077492113:"c69965e80d5b50d6099c0b5921282611593f0646a39b37935795340fe9723832",
}
def read(aid,name):
    p=root/(str(aid)+".zip")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==pins[aid]
    with zipfile.ZipFile(p) as z:
        names=[x for x in z.namelist() if x.split("/")[-1]==name]
        assert len(names)==1
        return z.read(names[0])
def integral(row):
    scale=math.lcm(*(v.denominator for v in row.values()))
    return {i:int(v*scale) for i,v in row.items() if v},scale
q=Fraction
rec=json.loads(read(17077492113,"affine-receipt.json"))
types=[("0006",37,2),("0008",2,1),("0015",44,1),("0024",39,3),("0104",118,1),("1014",100,3),("1015",16,1),("1104",51,2),("2004",113,3),("2006",5,1)]
offsets={};n=0
for label,ns,ng in types:offsets[label]=(n,ns,ng);n+=ns*ng
assert n==1117 and rec["original_coordinate_order"]==[list(x) for x in types]
raw=read(16875687754,"literal-equations.jsonl.gz")
assert hashlib.sha256(raw).hexdigest()=="cdf513e1528c18d234d1d206cfbff6f8c35fe583656694619d1d92a64135cd45"
rows=[]
for line in gzip.decompress(raw).splitlines():
    key,terms=json.loads(line);a={i:q(v) for i,v in terms}
    assert len(a)==len(terms) and all(0<=i<1117 for i in a)
    rows.append(a)
assert len(rows)==569
zoff=1117
for label,aid,h in [("0008",17017014463,1),("2006",17017932447,2),("1015",17077518177,7)]:
    b=json.loads(read(aid,"bridge-receipt.json"));off,ns,ng=offsets[label]
    H=b["homogeneous_paired_columns"];P=b["actual_prescribed_three_paired_columns"]
    assert ng==1 and len(H)==len(P)==ns
    for i in range(ns):
        assert len(H[i])==h and len(P[i])==3
        row={off+i:q(1)}
        row.update({zoff+j:-q(x) for j,x in enumerate(H[i]) if q(x)})
        row.update({1127+j:-q(x) for j,x in enumerate(P[i]) if q(x)})
        rows.append(row)
    zoff+=h
assert len(rows)==592 and zoff==1127
R=[integral(r)[0] for r in rows]
I=rec["rank_minor_rows"];J=rec["rank_minor_columns"];F=rec["homogeneous_free_coordinates"]
assert len(I)==len(set(I))==len(J)==len(set(J))==176
assert all(0<=i<len(R) for i in I)
assert sorted(J+F)==list(range(1127)) and len(F)==951
assert J==rec["homogeneous_pivot_coordinates"]
# Independently calculate the selected literal minor at a fresh prime.
p=1000037
M=[[R[i].get(j,0)%p for j in J] for i in I]
det=1
for k in range(len(J)):
    pivot=next(i for i in range(k,len(J)) if M[i][k])
    if pivot!=k:M[k],M[pivot]=M[pivot],M[k];det=-det%p
    a=M[k][k];det=det*a%p;inv=pow(a,-1,p)
    for i in range(k+1,len(J)):
        m=M[i][k]*inv%p
        if m:M[i][k:]=[(x-m*y)%p for x,y in zip(M[i][k:],M[k][k:])]
assert det
# Integer vectors independently clear denominators of each full kernel
# column, rather than multiplying rational matrices as in the producer.
U=rec["homogeneous_pivot_coefficients"]
assert len(U)==176 and all(len(v)==951 for v in U)
checks=0
for k,f in enumerate(F):
    vec={j:q(U[i][k]) for i,j in enumerate(J) if U[i][k]!="0"}
    vec[f]=q(1)
    V,scale=integral(vec)
    assert V[f]==scale and scale>0
    for a in R:
        assert sum(a.get(j,0)*v for j,v in V.items())==0
        checks+=1
assert checks==592*951
W=rec["witnesses"];old=rec["old_parameter_basis"]
assert len(W)==1127 and all(len(v)==3 for v in W)
assert [[q(v) for v in row] for row in old]==[[q(i==j) for j in range(3)] for i in range(3)]
particular_checks=0
for k in range(3):
    vec={j:q(W[j][k]) for j in range(1127) if W[j][k]!="0"}
    vec[1127+k]=q(1)
    V,scale=integral(vec)
    for a in R:
        assert sum(a.get(j,0)*v for j,v in V.items())==0
        particular_checks+=1
assert particular_checks==1776
out={"passed":True,"scope":"Complete fixed output 1006 plus three accepted incident matter types; shared authenticated coefficient archives",
     "independent_minor_prime":p,"independent_minor_residue":det,"exact_rank":176,
     "original_native_coordinates":1117,"local_homogeneous_coordinates":10,"old_parameter_coordinates":3,
     "fixed_old_kernel_dimension":951,"exact_integer_kernel_residuals":checks,
     "exact_integer_particular_residuals":particular_checks,"old_constraint_rank":0,
     "original_scalar_generator_rows":569,"original_scalar_literal_rows":2163,"matter_parameterization_rows":23,
     "artifact_sha256":pins,"score_credit":0}
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+"\n")
print(json.dumps(out,indent=2))
