"""Complete fixed-output 1006 coupling in original paired coordinates.

Every local contracted ghost column is retained. Its full old-admissible
basis and homogeneous scalar basis enter as auxiliary coordinates, and
the five old coefficient equations identify that basis with the shared
three-dimensional prescribed affine family. The original native
coordinates are never deleted. In particular nonadmissible old columns
are not silently replaced with a particular lift.
"""
import argparse,gzip,hashlib,json,sys,zipfile
from fractions import Fraction as F
from pathlib import Path
from flint import fmpq,fmpq_mat
from coupled_1006_three_affine import TYPES,solve
sys.set_int_max_str_digits(0)
HERE=Path(__file__).resolve().parent
T={label:(ns,ng) for label,ns,ng in TYPES}
def sha(b):return hashlib.sha256(b).hexdigest()
def read_member(root,spec,name):
    p=root/(str(spec["artifact"])+".zip")
    assert sha(p.read_bytes())==spec["sha256"],p
    with zipfile.ZipFile(p) as z:
        names=[x for x in z.namelist() if x.split("/")[-1]==name]
        assert len(names)==1,(p,name,names)
        return z.read(names[0])
def qmat(rows):return fmpq_mat([[fmpq(str(x)) for x in row] for row in rows])
def fractions(rows):return [list(map(F,row)) for row in rows]
def family():
    d=json.loads((HERE/"actual-old-affine-family.json").read_text())
    v=list(map(list,zip(d["particular_for_ratio"],*d["old_homogeneous_basis"])))
    assert len(v)==5 and qmat(v).rank()==3
    return fractions(v)
def grams():
    d=json.loads((HERE/"full-ghost-weight-transport-receipt.json").read_text())
    inverse=json.loads((HERE/"ghost-gram-inverse-receipt.json").read_text())
    out={}
    for r in d["records"]:
        label=r["label"];g=fractions(r["complete_gram"]);m=qmat(g)
        inv=next(x for x in inverse["records"] if x["label"]==label)
        assert m.nrows()==m.ncols()==T[label][1] and m.det()==fmpq(inv["determinant"])
        assert m*qmat(inv["inverse"])==fmpq_mat(m.nrows(),m.ncols(),[int(i==j) for i in range(m.nrows()) for j in range(m.ncols())])
        out[label]=g
    return out
def assemble(types,scalar_rows,columns,old_family,gram):
    offsets={};n=0
    for label,ns,ng in types:
        offsets[label]=(n,ns,ng);n+=ns*ng
    rows=[{int(j):F(v) for j,v in r.items() if F(v)} for r in scalar_rows]
    assert all(all(0<=j<n for j in r) for r in rows)
    old_rows=[{} for _ in rows];layout=[]
    cursor=n;seen=set()
    for spec,b in columns:
        label,j=spec["label"],spec["column"];off,ns,ng=offsets[label]
        assert (label,j) not in seen and 0<=j<ng;seen.add((label,j))
        assert tuple(b["terminal"])==tuple(map(int,label))
        assert b["scalar_coordinates"]==ns
        paired=b["status"]=="complete_single_ghost_coordinate_bridge"
        if paired:
            assert ng==1 and j==0
            H=fractions(b["homogeneous_paired_columns"])
            P=fractions(b["old_particular_paired_columns"])
            coeff=[F(1)]
        else:
            assert b["status"]=="complete_contracted_ghost_column_bridge"
            assert b["ghost_column"]==j and b["complete_ghost_columns"]==ng
            H=fractions(b["homogeneous_contracted_columns"])
            P=fractions(b["old_particular_contracted_columns"])
            coeff=gram[label][j]
        B=fractions(b["old_admissible_basis"])
        h,r=b["homogeneous_dimension"],b["old_rank"]
        assert len(H)==len(P)==ns and len(B)==5
        assert all(len(v)==h for v in H) and all(len(v)==r for v in P+B)
        assert b["factor_rank"]+h==ns
        if h:assert qmat(H).rank()==h
        if r:assert qmat(B).rank()==r
        y=cursor;z=y+h;cursor=z+r
        # Each row is the full ghost contraction on the same native
        # scalar copy; retain all off-diagonal Gram terms.
        for i in range(ns):
            a={off+i*ng+k:x for k,x in enumerate(coeff) if x}
            a.update({y+k:-x for k,x in enumerate(H[i]) if x})
            a.update({z+k:-x for k,x in enumerate(P[i]) if x})
            rows.append(a);old_rows.append({})
        # Exactly five equations: B * local old coordinates equals
        # the common five original old coefficients, with BOTH
        # homogeneous directions kept as independent parameters.
        for i in range(5):
            rows.append({z+k:x for k,x in enumerate(B[i]) if x})
            old_rows.append({k:-x for k,x in enumerate(old_family[i]) if x})
        layout.append({"label":label,"column":j,"native_offset":off,"scalar_copies":ns,
                       "ghost_copies":ng,"homogeneous_offset":y,"homogeneous_dimension":h,
                       "local_old_offset":z,"local_old_dimension":r,"paired_input":paired})
    return rows,old_rows,cursor,layout,seen
def dense(rows,n):return [[r.get(j,F(0)) for j in range(n)] for r in rows]
def main():
    a=argparse.ArgumentParser();a.add_argument("--archives",type=Path,required=True)
    a.add_argument("--manifest",type=Path,required=True);a.add_argument("--output",type=Path,required=True)
    a.add_argument("--require-complete",action="store_true");a.add_argument("--control",action="store_true");a=a.parse_args()
    manifest=json.loads(a.manifest.read_text())
    raw=read_member(a.archives,manifest["scalar"],"literal-equations.jsonl.gz")
    assert sha(raw)=="cdf513e1528c18d234d1d206cfbff6f8c35fe583656694619d1d92a64135cd45"
    scalar_rows=[]
    for line in gzip.decompress(raw).splitlines():
        key,terms=json.loads(line);v={int(j):F(x) for j,x in terms}
        assert len(v)==len(terms);scalar_rows.append(v)
    assert len(scalar_rows)==569
    columns=[]
    for spec in manifest["columns"]:
        name="bridge-receipt.json" if spec["kind"]=="paired" else "contracted-bridge-receipt.json"
        b=json.loads(read_member(a.archives,spec,name))
        assert b["score_credit"]==0
        columns.append((spec,b))
    rows,old_rows,n,layout,seen=assemble(TYPES,scalar_rows,columns,family(),grams())
    wanted={(label,j) for label,ns,ng in TYPES for j in range(ng)}
    assert len(wanted)==18
    if a.require_complete:assert seen==wanted
    result=solve(dense(rows,n),dense(old_rows,3),min(n,len(rows)))
    result.update(scope="Exact fixed-output 1006 affine coupling for the listed complete matter columns; global third and fourth page decisions still open",
       original_native_coordinates=1117,auxiliary_coordinates=n-1117,original_scalar_generator_rows=569,
       original_scalar_literal_rows=2163,original_coordinate_order=TYPES,local_layout=layout,
       old_parameter_coordinates=3,complete_matter_columns=sorted(seen),missing_matter_columns=sorted(wanted-seen),
       full_incident_matter_complete=seen==wanted,archive_pins=manifest,score_credit=0)
    if a.control:
        assert seen=={("0008",0),("2006",0),("1015",0)}
        assert sum(x["homogeneous_dimension"] for x in layout)==10
        assert result["rank"]==176+sum(x["local_old_dimension"] for x in layout)
        assert result["homogeneous_new_coordinate_dimension"]==951
        assert result["exact_old_constraint_rank"]==0 and result["all_three_old_directions_admissible"]
    a.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ("witnesses","rank_minor_rows","rank_minor_columns","homogeneous_pivot_coefficients","homogeneous_free_coordinates","homogeneous_pivot_coordinates")},indent=2))
if __name__=="__main__":main()
