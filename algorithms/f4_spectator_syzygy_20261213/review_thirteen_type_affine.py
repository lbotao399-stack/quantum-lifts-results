"""Independent rational replay of the 13-type affine checkpoint.
Usage: python review_thirteen_type_affine.py <16984163166.zip>
The complete native row residuals are certified by the cited Actions job;
this script independently checks the shared old-variable composition.
"""
import hashlib,json,sys,zipfile
from fractions import Fraction as Q
from pathlib import Path
sys.set_int_max_str_digits(0)
p=Path(__file__).parent
read=lambda f:json.loads((p/f).read_text())
a=read("thirteen-type-affine-audit.json")
def git_blob(path):
    z=path.read_bytes()
    return hashlib.sha1(b"blob "+str(len(z)).encode()+b"\0"+z).hexdigest()
for k,f in (("family","actual-old-affine-family.json"),("old_review","old-affine-matter-review.json"),("twelve_type_audit","twelve-type-matter-log-audit.json")):
    assert git_blob(p/f)==a["source_blobs"][k]
f=read("actual-old-affine-family.json");r=read("old-affine-matter-review.json");t=read("twelve-type-matter-log-audit.json")
z=Path(sys.argv[1])
assert hashlib.sha256(z.read_bytes()).hexdigest()==a["artifact_sha256"]
with zipfile.ZipFile(z) as archive:
    j=json.loads(archive.read("affine.json"))
for k,v in a["completed_1202_log"].items():
    assert j[k]==v,(k,j[k],v)
assert j["scalar_rank"]==j["augmented_rank"]==9804
assert j["scalar_homogeneous_dimension"]==9 and not j["old_constraints"]
assert j["exact_ward_basis_residuals"]==20007*29
assert j["exact_full_residual_checks"]==(20007+4814)*14
zero=["0"]*5
identity=[[str(int(i==k)) for k in range(5)] for i in range(5)]
assert j["all_kernel_old_coordinates"]==[zero]*9+identity
cols=[f["particular_for_ratio"],*f["old_homogeneous_basis"]]
dot=lambda x,y:sum(Q(u)*Q(v) for u,v in zip(x,y,strict=True))
values=[[dot(v["coefficients"],c) for c in cols] for v in r["literal_value_basis"]]
assert values==[[3969,0,0],[-14,0,0],[81,0,0]]
assert all(dot(v,c)==0 for v in r["old_matter_constraints"] for c in cols)
h=t["combined_twelve_scalar_homogeneous"]+9
assert h==a["scalar_homogeneous_dimension"]==79
assert h+t["combined_old_dimension"]==a["combined_matter_kernel_dimension"]==83
assert h+3==a["prescribed_ray_linear_dimension"]==82
assert h+2==a["fixed_nonzero_scale_affine_dimension"]==81
print("Verified: 13-type matter-only affine dimension 81 at fixed prescribed nonzero scale; both old homogeneous directions retained; no page decision.")
