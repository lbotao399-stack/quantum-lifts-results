"""Determine polarized Taylor cohomology by subtracting known summands from native rotation minors."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from bmn_sources import SOURCE_BLOBS
from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest
from exact_window_charges import known_lengths
from level26_cohomology import edge_bounds
from polarized_cochains import polarized_column
from schur_characters import partitions


def calculate(repository, data, n, source, census, edges):
    known, pins = known_lengths(data,n,source,census)
    colour=colour_traces(repository)
    from exact_dims import character
    new=[]
    weights=set()
    for path in edges:
        if path.name in pins:
            raise ValueError("Repeated edge archive")
        # The archive contains its rank, native-order charge and two independently selected frames.
        with ZipFile(path) as archive:
            weight=tuple(json.loads(archive.read("review.json"))["weight"])
        q=sum(weight)
        w,upper=edge_bounds(repository,data,path,colours=n,degree=q)
        if w in weights or w!=weight:
            raise ValueError("Repeated or inconsistent rotation weight")
        weights.add(w)
        shapes=[s for s in partitions(q) if len(s)<3 or s[2]<=3]
        mult=rotation_character(w,shapes)
        unknown=set(mult)-known.keys()
        if len(unknown)!=1:
            raise ValueError(("The native rotation must isolate one new Taylor diagram",w,unknown))
        shape,=unknown
        m=mult[shape]
        by_length=[]
        for y,v in enumerate(upper):
            residual=v-sum(k*known[s][y] for s,k in mult.items() if s!=shape)
            h,remainder=divmod(residual,m)
            if h<0 or remainder:
                raise ArithmeticError(("Nonintegral or negative residual length bound",w,y))
            by_length.append(h)
        cochains=[polarized_column(n,shape,y,colour,character) for y in range(q+1)]
        signed=[sum(p*(-1)**y*r[p] for y,r in enumerate(cochains)) for p in (-1,1)]
        if min(signed)<0 or [sum(by_length[1::2]),sum(by_length[::2])] != signed:
            raise ArithmeticError(("The parity indices do not saturate the native upper bounds",w,shape,signed,by_length))
        pins[path.name]=digest(path)
        new.append(dict(edge=path.name,weight=w,diagram=shape,multiplicity=m,
                        by_length=by_length,negative=signed[0],positive=signed[1]))
        known[shape]=tuple(by_length)
    return dict(colours=n,derivative_free_blob=SOURCE_BLOBS[n],input_sha256=pins,diagrams=new)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    for k in ("source","census"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--edge",action="append",type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    record=calculate(a.repository.resolve(),a.data,a.colours,a.source,a.census,a.edge)
    raw=(json.dumps(record,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The exact rotation multiplicities differ")
    print([(d["diagram"],d["negative"],d["positive"]) for d in record["diagrams"]])
