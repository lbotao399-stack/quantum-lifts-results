"""Check whole rotation ranks at the second prime against native ordinary charge characters."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import SOURCE_BLOBS
from bmn_taylor_descendants import weyl_shifts
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from frontier import CUTOFFS
from review_exact_window_charges import cycle_characters
from review_rotation_page_indices import native_cochains


def check(repository,data,source,census,packet):
    result=read(packet)
    n=result["colours"]
    known,pins=known_lengths(data,n,source,census)
    if result["derivative_free_blob"]!=SOURCE_BLOBS[n]:
        raise ValueError("The derivative-free input differs")
    cochains=data/f"su{n}-cochains.csv.gz"
    ordinary=native_cochains(cochains,n,CUTOFFS[n])
    colour_traces(repository)
    from exact_dims import character
    checked=[]
    for record in result["diagrams"]:
        name=record["edge"]
        if Path(name).name!=name or name in pins:
            raise ValueError("Invalid archive name")
        path=data/name
        pins[name]=digest(path)
        with ZipFile(path) as archive:
            edge=json.loads(archive.read("review.json"))
        w=tuple(edge["weight"])
        q=sum(w)
        if (w!=tuple(record["weight"]) or (edge["colours"],edge["check_prime"])!=(n,1000033)
                or edge["character_sha256"]!=digest(cochains)
                or [b["length"] for b in edge["lengths"]]!=list(range(1,q+1))):
            raise ValueError("The second-prime calculation has a different scope")
        shifts=[(tuple(a+b for a,b in zip(w,v,strict=True)),sign) for v,sign in weyl_shifts()]
        shifts=[(v,sign) for v,sign in shifts if min(v)>=0]
        chars=cycle_characters(q,[v for v,_ in shifts],character)
        mult=Counter()
        co=Counter()
        for v,sign in shifts:
            for s,k in chars[v].items():
                mult[s]+=sign*k
            for yp,k in ordinary[v].items():
                co[yp]+=sign*k
        if min(mult.values())<0 or min(co.values())<0:
            raise ArithmeticError("Negative highest-weight multiplicity")
        mult=+mult
        shape=tuple(record["diagram"])
        if mult.keys()-known.keys()!={shape} or mult[shape]!=record["multiplicity"]:
            raise ValueError("Signed permutation cycles do not isolate this diagram")
        incoming=0
        exact=[0]
        for b in edge["lengths"]:
            y=b["length"]
            dim=co[y,1]+co[y,-1]
            if dim!=b["dimension"] or b["incoming"]!=incoming:
                raise ArithmeticError("The second-prime edge or its native dimension differs")
            exact.append(dim-incoming-b["outgoing"])
            incoming=b["outgoing"]
        signed=[sum(p*(-1)**y*k for (y,c),k in co.items() if c==p) for p in (-1,1)]
        if incoming or min(exact)<0 or signed!=[sum(exact[1::2]),sum(exact[::2])]:
            raise ArithmeticError(("The two native rotation indices are not saturated",w))
        known[shape]=tuple(record["by_length"])
        h=known[shape]
        if (len(h)!=q+1 or min(h)<0 or (sum(h[1::2]),sum(h[::2]))!=(record["negative"],record["positive"])
                or exact!=[sum(m*known[s][y] for s,m in mult.items()) for y in range(q+1)]):
            raise ArithmeticError("The length multiplicities do not reconstruct the native rotation")
        checked.append(dict(weight=w,diagram=shape,full_rotation_by_length=exact,diagram_dimension=sum(h)))
    if result["input_sha256"]!=pins:
        raise ValueError("The degree extension inputs differ")
    return dict(colours=n,packet_sha256=digest(packet),native_cochains_sha256=digest(cochains),rotations=checked)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","source","census","packet"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    record=check(a.repository.resolve(),a.data,a.source,a.census,a.packet)
    raw=(json.dumps(record,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The independent length review differs")
    print([(r["weight"],r["diagram_dimension"]) for r in record["rotations"]])
