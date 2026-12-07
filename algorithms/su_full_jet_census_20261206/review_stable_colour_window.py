"""Check the stable-image census by Young restriction, signed cycle traces and native rational ranks."""
import argparse
from collections import Counter, defaultdict
from hashlib import sha1
import json
from pathlib import Path

from flint import fmpq_mat
from bmn_sources import SOURCE_BLOBS
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from low_levels import native
from orbit_level import dominant
from review_exact_window_charges import cycle_characters


def single_trace_check(repository, characters):
    native(repository)
    from fortuity.full.words import necklaces_with_letters, Q_word
    from g2_full_classical_screen_v1 import contents

    tests = Counter()
    for w, types in characters.items():
        q = sum(w)
        if q < 2 or q > 6:
            continue
        outgoing = 0
        previous = []
        for y in range(2,q+2):
            words = sorted(word for content in contents(w,y)
                           for word in necklaces_with_letters(tuple(sorted(content))))
            lookup = {word:i for i,word in enumerate(words)}
            matrix = fmpq_mat(len(words),len(previous))
            for j,word in enumerate(previous):
                for coefficient,dest in Q_word(word):
                    matrix[lookup[dest],j] = coefficient
            rank = matrix.rank()
            if y>2:
                length = y-1
                shape = (q-length+1,) + (1,)*(length-1)
                if len(previous)-outgoing-rank != types.get(shape,0):
                    raise ArithmeticError(("Stable hook and native trace ranks differ",w,length))
                tests.update(length_sectors=1, cyclic_words=len(previous))
            outgoing, previous = rank, words
        tests["dominant_charges"] += 1
    return tests


def check(repository,data,source,charges,packet,faces=None,previous_charges=()):
    item = read(packet)
    n, end = item["colours"],item["cutoff"]
    if (n not in CUTOFFS or end != CUTOFFS[n] or item["derivative_free_blob"] != SOURCE_BLOBS[n]
            or item["columns"] != ["weight","classical","stable_image","fortuitous","proper_products",
                                    "quotient_after_products_and_dotted_translations"]):
        raise ValueError("Wrong scope or output columns")
    fixed = {charges.name:charges, charges.stem+"-review.json":charges.with_name(charges.stem+"-review.json")}
    face_paths = [faces] if isinstance(faces, Path) else (faces or [])
    for path in [*previous_charges,*face_paths]:
        if path.name in fixed:
            raise ValueError("Duplicate product certificate name")
        fixed[path.name]=path
        fixed[path.stem+"-review.json"]=path.with_name(path.stem+"-review.json")
    for name,value in item["input_sha256"].items():
        if Path(name).name!=name or digest(fixed.get(name,data/name))!=value:
            raise ValueError(("Input changed",name))
    name = f"su{n}-mixed-product-window"
    base = read(data/(name+".json"))
    required = {name+".json",name+"-review.json",f"su{n}-bmn-sources.json","one-direction-review.json",*fixed}
    if n==4:
        required.update(("su4-pure-all-lengths.json","su4-pure-rational-cycle-review.json"))
    if (set(item["input_sha256"])!=required
            or read(data/(name+"-review.json"))["packet_sha256"]!=digest(data/(name+".json"))
            or read(fixed[charges.stem+"-review.json"])["packet_sha256"]!=digest(charges)):
        raise ValueError("The reviewed product and cohomology inputs are required")
    deficits = {tuple(s):v for s,v in base["diagram_codimensions"]}
    colour_traces(repository)
    from exact_dims import partitions, character
    saturated=set()
    classical_faces={tuple(w):h for w,h,_ in read(charges)["exact_ordinary_charges"]}
    accepted = {(digest(charges),digest(fixed[charges.stem+"-review.json"]))}
    for path in previous_charges:
        old = read(path)
        review_path = fixed[path.stem+"-review.json"]
        previous = {(tuple(w),h) for w,h,_ in old["exact_ordinary_charges"]}
        if ((old["colours"],old["cutoff"],old["derivative_free_blob"]) != (n,end,SOURCE_BLOBS[n])
                or read(review_path)["packet_sha256"] != digest(path)
                or not previous <= classical_faces.items()):
            raise ArithmeticError("An earlier reviewed dimension differs on the enlarged charge table")
        accepted.add((digest(path),digest(review_path)))
    for path in face_paths:
        reviewed=read(fixed[path.stem+"-review.json"])
        if (reviewed["packet_sha256"]!=digest(path) or reviewed["colours"]!=n
                or (reviewed["charges_sha256"],reviewed["charge_review_sha256"]) not in accepted):
            raise ValueError("The stable product witness has a different review")
        for row in reviewed["faces"]:
            w=tuple(row["weight"])
            diagonal_rank=sum(r[1] for r in row["length_ranks_and_determinants"])
            kernel_rank=row.get("independent_kernel_products",{}).get("rank",0)
            if (diagonal_rank+kernel_rank!=classical_faces[w]
                    or any(not r[2] or not r[3] for r in row["length_ranks_and_determinants"])):
                raise ArithmeticError("The two-prime determinants do not span the measured cohomology")
            saturated.update(cycle_characters(sum(w),[w],character)[w])
    for s in saturated:
        if deficits.setdefault(s,0):
            raise ArithmeticError("An evaluated product face meets a nonzero quotient")
    raw = source.read_bytes()
    if sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()!=SOURCE_BLOBS[n]:
        raise ValueError("The derivative-free native source differs")
    bmn = {}
    for col in json.loads(raw)["columns"]:
        theta = col["lam"]
        shape = tuple(sum(x>=i for x in theta) for i in range(1,theta[0]+1))
        quotient = sum(row["h"]-row["grav"] for row in col["sectors"])
        if not col["all_checks"] or any(row["BH"]!=row["h"]-row["grav"] for row in col["sectors"]):
            raise ValueError("The derivative-free ranks are incomplete")
        bmn[shape] = quotient
    for s,value in bmn.items():
        if value:
            if (sum(s)<=n+2 or len(s)<2 or s[1]<2 or
                    any(v for t,v in bmn.items() if sum(t)<=sum(s)-2)):
                raise ValueError("Graviton ranks do not determine this proper-product image")
            deficits[s] = value
    rectangle = {}
    if n==4:
        rows=read(data/"su4-pure-all-lengths.json")["by_length"]
        total=sum(r["dimension"]-r["outgoing"]-r["incoming"] for r in rows)
        image=sum(r["products_of_translated_traces"] for r in rows)
        if total-image!=1 or [(r["length"],r["primitive"]) for r in rows if r["primitive"]]!=[(9,1)]:
            raise ArithmeticError("The rectangle complement differs")
        deficits[6,6] = rectangle[6,6] = total-image
    if item["diagram_product_quotients"]!=[[list(s),v] for s,v in sorted(deficits.items())]:
        raise ArithmeticError("A diagram product multiplicity differs")

    stable, bad_after_one = {}, {():False}
    for q in range(1,end//2+1):
        for s in partitions(q):
            if len(s)>2 and s[2]>3:
                continue
            removable = [tuple(x for x in (*s[:i],k-1,*s[i+1:]) if x)
                         for i,k in enumerate(s) if i+1==len(s) or k>s[i+1]]
            # One downward Young branch for each restricted slot. A second
            # branch is required because a positive one-slot trace vanishes.
            bad_after_one[s]=any(bad_after_one[t] or (bool(t) and stable.get(t)!=0) for t in removable)
            if len(s)==1 or s[1]==1 or s in saturated:
                stable[s]=0
            elif s in bmn or s in rectangle:
                stable[s]=bmn[s] if s in bmn else rectangle[s]
            elif s in deficits and not any(bad_after_one[t] for t in removable):
                stable[s]=deficits[s]
    if item["diagram_fortuity"]!=[[list(s),v] for s,v in sorted(stable.items())]:
        raise ArithmeticError("Young restriction yields different stable-image multiplicities")

    scope={r[2:7] for r in blocks(n,end) if any(r[2:7]) and r[-2:]==(0,1)}
    chars={}
    for q in range(1,end//2+1):
        ws=sorted({dominant(w) for w in scope if sum(w)==q})
        chars.update(cycle_characters(q,ws,character))
    classical={tuple(w):h for w,h,_ in read(charges)["exact_ordinary_charges"]}
    outside={}
    for w in scope:
        m=chars[dominant(w)]
        if m.keys()<=deficits.keys():
            outside[w]=sum(k*deficits[s] for s,k in m.items())
    rows=[]
    levels,degrees=defaultdict(Counter),defaultdict(Counter)
    for w in sorted(scope & classical.keys()):
        m=chars[dominant(w)]
        if m.keys()-stable.keys():
            continue
        f=sum(k*stable[s] for s,k in m.items())
        h=classical[w]
        p=joint=None
        if w in outside:
            p=h-outside[w]
            joint=0
            if outside[w]:
                for a,b,sign in ((0,0,1),(1,0,-1),(0,1,-1),(1,1,1)):
                    v=(w[0]-a,w[1]-b,*w[2:])
                    if min(v)<0 or not any(v):
                        continue
                    if v not in outside:
                        joint=None
                        break
                    joint+=sign*outside[v]
        rows.append([list(w),h,h-f,f,p,joint])
        for c in (levels[2*sum(w)+sum(w[:2])],degrees[sum(w)]):
            c.update(charges=1,nonzero_charges=int(h>0),dimension=h,stable=h-f,fortuitous=f,
                     nonzero_with_products=int(h>0 and p is not None),dimension_with_products=h if p is not None else 0)
    if (item["charges"]!=rows or item["levels"]!={str(j):dict(v) for j,v in levels.items()}
            or item["degrees"]!={str(q):dict(v) for q,v in degrees.items()}
            or item["total"]!=sum(degrees.values(),Counter())):
        raise ArithmeticError("The signed-cycle reconstruction differs")
    for old,h,k,joint in base["charges"]:
        if outside[tuple(old)]!=k:
            raise ArithmeticError("A preceding proper-product quotient changed")
    return dict(colours=n,packet_sha256=digest(packet),young_diagrams=len(stable),
                stable_trace_control=single_trace_check(repository,chars),
                signed_cycle_weights=len(chars),positive_charge_manifest=len(scope),total=item["total"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("repository","source","charges","packet"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--faces",type=Path,action="append")
    p.add_argument("--previous-charges",type=Path,action="append",default=[])
    out=p.add_mutually_exclusive_group(required=True)
    out.add_argument("--out",type=Path)
    out.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=check(a.repository.resolve(),a.data,a.source,a.charges,a.packet,a.faces,a.previous_charges)
    raw=(json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The stable-image review differs")
    print(result["stable_trace_control"],result["total"])
