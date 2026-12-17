"""Exact fixed-output 1006 affine membership with three accepted incident matter blocks.
All 1117 native paired variables are retained. The ten local homogeneous
coordinates are auxiliary unknowns, not a projection. The three old parameters
are the prescribed scale and both old homogeneous directions.
"""
import argparse, gzip, hashlib, json, math, zipfile, sys
sys.set_int_max_str_digits(0)
from fractions import Fraction as F
from pathlib import Path
from flint import fmpq, fmpq_mat, nmod_mat

TYPES=[("0006",37,2),("0008",2,1),("0015",44,1),("0024",39,3),
       ("0104",118,1),("1014",100,3),("1015",16,1),("1104",51,2),
       ("2004",113,3),("2006",5,1)]
PINS={
 "scalar":(16875687754,"3d5b55a213c0f9d8250f0c886dd669593de3d11186e706f4ce2cfb76a87dd0be"),
 "0008":(17017014463,"5404a6aa4464a02aef471b310cc46362e3f15e78c00861a3e6f0dd725285fc3a"),
 "2006":(17017932447,"2a0b42537d1d1b69665e5b0b00f1b185f95a5c814b6095acf135f18e1269a5c2"),
 "1015":(17077518177,"a17d091edd64ae9eb82355c534a7c0cf36ab0cd10c6356380dd49aeb5f1d99cd"),
}
def sha(b): return hashlib.sha256(b).hexdigest()
def archive(root,key):
    aid,digest=PINS[key]
    b=(root/(str(aid)+".zip")).read_bytes()
    assert sha(b)==digest,(key,sha(b))
    return zipfile.ZipFile(root/(str(aid)+".zip"))
def member(z,name):
    n=[x for x in z.namelist() if x.split("/")[-1]==name]
    assert len(n)==1,(name,n)
    return z.read(n[0])
def mat(rows): return fmpq_mat([[fmpq(str(x)) for x in row] for row in rows])
def sub(a,rows,cols): return fmpq_mat([[a[i,j] for j in cols] for i in rows])
def pivots(A,prime):
    def mod(q): return int(q.numerator)%prime*pow(int(q.denominator)%prime,-1,prime)%prime
    B=nmod_mat([[mod(x) for x in row] for row in A],prime)
    T,rank=B.transpose().rref()
    I=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(rank)]
    C=nmod_mat([[mod(x) for x in A[i]] for i in I],prime)
    R,r=C.rref()
    assert rank==r
    J=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)]
    return I,J
def solve(A,R,upper):
    m,n=len(A),len(A[0])
    assert len(R)==m and all(len(row)==3 for row in R)
    # Clear each row's denominators and common content, preserving its equation.
    AA=[];RR=[]
    for a,b in zip(A,R):
        scale=math.lcm(*(x.denominator for x in a+b))
        v=[int(x*scale) for x in a+b]
        g=math.gcd(*v) or 1
        AA.append([x//g for x in v[:n]])
        RR.append([x//g for x in v[n:]])
    AF=[[F(x) for x in row] for row in AA]
    options=[(p,*pivots(AF,p)) for p in (1000003,1000033,1048571)]
    prime,I,J=max(options,key=lambda x:len(x[1]))
    rank=len(I)
    assert rank<=upper
    B=mat(AA);D=mat(RR)
    C=sub(B,I,J);assert C.det()!=0
    # Retain the entire fixed-old homogeneous kernel in a complete
    # coordinate presentation, with the identity on every free coordinate.
    # The exact row-span equality also proves the upper rank bound even
    # if the independently known bound is not saturated.
    free_new=[k for k in range(n) if k not in J]
    U=C.solve(sub(B,I,free_new))
    assert sub(B,list(range(m)),J)*U==sub(B,list(range(m)),free_new)
    assert len(free_new)==n-rank
    print("COMPLETE_HOMOGENEOUS_PRESENTATION",rank,len(free_new),m*len(free_new),flush=True)
    X=C.solve(-sub(D,I,list(range(3))))
    E=sub(B,list(range(m)),J)*X+D
    # All old coefficients satisfying E v=0 admit a solution; all others do not.
    er,rr=E.rref()
    ep=[next(j for j in range(3) if er[i,j]) for i in range(rr)]
    free=[j for j in range(3) if j not in ep]
    V=[[F(int(i==j)) for j in free] for i in range(3)]
    for i,j in enumerate(ep):
        V[j]=[-F(str(er[i,k])) for k in free]
    W=[[F(0) for _ in free] for _ in range(n)]
    for i,j in enumerate(J):
        W[j]=[sum(F(str(X[i,k]))*V[k][l] for k in range(3)) for l in range(len(free))]
    # Independent original-rational residual check (not the cleared FLINT matrix).
    checks=0
    for a,b in zip(A,R):
        terms=[(j,x) for j,x in enumerate(a) if x]
        for l in range(len(free)):
            assert sum(x*W[j][l] for j,x in terms)+sum(b[k]*V[k][l] for k in range(3))==0
            checks+=1
    return dict(rank=rank,rank_upper=upper,modular_ranks={str(p):len(i) for p,i,j in options},
        rank_minor_prime=prime,rank_minor_rows=I,rank_minor_columns=J,
        exact_old_constraint_rank=rr,old_constraints=[[str(er[i,j]) for j in range(3)] for i in range(rr)],
        old_parameter_basis=[[str(x) for x in row] for row in V],
        witnesses=[[str(x) for x in row] for row in W],
        original_equation_residual_checks=checks,
        prescribed_nonzero_scale_possible=any(V[0]),
        all_three_old_directions_admissible=(rr==0),
        homogeneous_new_coordinate_dimension=n-rank,
        homogeneous_free_coordinates=free_new,
        homogeneous_pivot_coordinates=J,
        homogeneous_pivot_coefficients=[[str(-U[i,j]) for j in range(U.ncols())] for i in range(U.nrows())],
        exact_homogeneous_row_checks=m*len(free_new))
def main():
    a=argparse.ArgumentParser();a.add_argument("--archives",type=Path,required=True);a.add_argument("--output",type=Path,required=True);a=a.parse_args()
    offsets={};n=0
    for label,ns,ng in TYPES: offsets[label]=(n,ns,ng);n+=ns*ng
    assert n==1117
    with archive(a.archives,"scalar") as z:
        raw=member(z,"literal-equations.jsonl.gz")
        assert sha(raw)=="cdf513e1528c18d234d1d206cfbff6f8c35fe583656694619d1d92a64135cd45"
        records=[json.loads(l) for l in gzip.decompress(raw).splitlines()]
    assert len(records)==569
    A=[];R=[]
    for key,terms in records:
        row=[F(0)]*1127
        for j,x in terms: assert 0<=j<1117 and row[j]==0;row[j]=F(x)
        A.append(row);R.append([F(0)]*3)
    zoff=1117
    for label,h in (("0008",1),("2006",2),("1015",7)):
        with archive(a.archives,label) as z: b=json.loads(member(z,"bridge-receipt.json"))
        off,ns,ng=offsets[label]
        H=b["homogeneous_paired_columns"];P=b["actual_prescribed_three_paired_columns"]
        assert ng==1 and len(H)==len(P)==ns
        assert all(len(r)==h for r in H) and all(len(r)==3 for r in P)
        for i in range(ns):
            row=[F(0)]*1127;row[off+i]=F(1)
            for j in range(h):row[zoff+j]=-F(H[i][j])
            A.append(row);R.append([-F(x) for x in P[i]])
        zoff+=h
    assert zoff==1127 and len(A)==592
    out=solve(A,R,153+23)
    out.update(scope="Complete fixed output 1006 plus three accepted incident matter blocks only; other outputs and unsolved matter blocks remain necessary",
        original_native_coordinates=1117,local_homogeneous_coordinates=10,old_parameter_coordinates=3,
        scalar_literal_generator_rows=569,scalar_original_rows=2163,added_matter_parameterization_rows=23,
        original_coordinate_order=TYPES,archive_pins=PINS,score_credit=0)
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps({k:v for k,v in out.items() if k not in ("witnesses","rank_minor_rows","rank_minor_columns","homogeneous_pivot_coefficients","homogeneous_free_coordinates","homogeneous_pivot_coordinates")},indent=2))
if __name__=="__main__":main()
