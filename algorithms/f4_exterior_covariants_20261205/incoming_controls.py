"""Interpolate independent middle probes and compare them against every original incoming action."""
import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from exterior_action import assignment
from determinant_image import matrix
from incoming_matrix import FAMILIES, HERE, MIDDLE, P, source
from middle_polarization import check_identity, evaluate_groups, substitutions
from native_action import bracket, components, value
from coupling import highest


def reduce_rational(x):
    v=Fraction(x)
    return v.numerator*pow(v.denominator,-1,P)%P


def probes(data):
    native,_=components()
    fields,_,coords=assignment(native)
    outgoing=json.loads(gzip.decompress((MIDDLE/"middle-action.json.gz").read_bytes()))
    result=[]
    for shape in ("4431","4332"):
        bank=json.loads(gzip.decompress((MIDDLE/f"middle-{shape}.json.gz").read_bytes()))
        rules=substitutions(shape)
        check_identity(shape,rules)
        by_field=defaultdict(lambda:np.zeros((52,2),dtype=np.int64))
        for i,pair in enumerate(((2,3),(1,2))):
            for transform,weight in rules[pair].items():
                by_field[transform][:,i]+=reduce_rational(weight)*coords[-1]
        directions=[(((np.asarray(t) @ fields.reshape(4,676)).reshape(4,26,26)%P).astype(float),weights%P)
                    for t,weights in by_field.items() if np.any(weights%P)]
        n=len(bank["recipes"])
        values=np.zeros((n,3),dtype=np.int64)
        seen=set()
        for kind in ("traces","graphs"):
            for ids,vals in evaluate_groups(bank,kind,native,directions):
                if seen.intersection(ids):
                    raise ArithmeticError("Duplicated middle probe")
                values[ids,:2]=vals
                seen.update(ids)
        if len(seen)!=n:
            raise ArithmeticError("Missing native middle probes")
        values[:,2]=[reduce_rational(v[1]) for v in outgoing[shape]]
        # In separated highest coordinates each diagonal colour block is four times its native minor.
        square=matrix(4*np.asarray(bank["rows"],dtype=np.int32)[:,bank["pivots"]]%P)
        target=matrix(values)
        vectors=square.solve(target)
        if square*vectors!=target:
            raise ArithmeticError("Original middle probe is not reproduced")
        result.extend([int(x) for x in row] for row in vectors.tolist())
    if len(result)!=3720:
        raise ArithmeticError("Incomplete common middle frame")
    return result


def third_values(shape):
    native,bases=components()
    x,v,_=assignment(native)
    bank=json.loads(gzip.decompress((MIDDLE/(shape+".json.gz")).read_bytes()))
    rule=highest(tuple(map(int,bank["shape"])),3)
    q=(2,3) if shape=="third-4331" else (1,2)
    second={pair:(v if pair==q else np.zeros_like(v)) for pair in combinations(range(4),2)}
    images={(i,j,k):bracket(x[i],second[j,k])-bracket(x[j],second[i,k])+bracket(x[k],second[i,j])
            for i,j,k in combinations(range(4),3)}
    return [str(value(rec,rule,x,images,bases)) for rec in bank["recipes"]]


def check(data,archives,probe_path,third):
    vectors=np.asarray(json.loads(probe_path.read_bytes()),dtype=np.int64)
    if vectors.shape!=(3720,3):
        raise ArithmeticError("Incomplete independent middle test")
    exterior=json.loads(gzip.decompress((data/"exterior-action.json.gz").read_bytes()))
    report={}
    for name in FAMILIES:
        bank=json.loads(gzip.decompress(source(name,data).read_bytes()))
        n=len(bank["recipes"])
        buf=gzip.decompress((archives/(name+".u16.gz")).read_bytes())
        arr=np.frombuffer(buf,dtype="<u2").reshape(n,3720)
        actual=arr @ vectors %P
        if name.startswith("third-"):
            expected=[reduce_rational(v) for v in json.loads((third/(name+".json")).read_bytes())]
            col=int(name=="third-3332")
        else:
            expected=[reduce_rational(v[1]) for v in exterior[name]]
            # These are the two sectors whose coefficient at Y23 vanishes.
            col=int(name in ("3322-sym","4222-alt"))
        if not np.array_equal(expected,actual[:,col]) or np.any(actual[:,2]):
            raise ArithmeticError(("An independently evaluated incoming image or its classical square failed",name))
        report[name]={"rows":n,"source_image_values":n,"square_zero_values":n,
                      "coordinate_sha256":sha256(buf).hexdigest(),
                      "checked_image_sha256":sha256(actual[:,col].astype("<u2").tobytes()).hexdigest()}
    return {"families":report,"incoming_images_checked":sum(row["rows"] for row in report.values()),
            "classical_squares_checked":sum(row["rows"] for row in report.values()),
            "middle_test_sha256":sha256(probe_path.read_bytes()).hexdigest()}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="task",required=True)
    m=sub.add_parser("middle")
    m.add_argument("--out",type=Path,required=True)
    m.add_argument("--data",type=Path,default=HERE/"data")
    t=sub.add_parser("third")
    t.add_argument("--family",choices=("third-4331","third-3332"),required=True)
    t.add_argument("--out",type=Path,required=True)
    c=sub.add_parser("check")
    c.add_argument("--data",type=Path,default=HERE/"data")
    c.add_argument("--archives",type=Path,required=True)
    c.add_argument("--middle",type=Path,required=True)
    c.add_argument("--third",type=Path,required=True)
    c.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    if args.task=="middle":
        result=probes(args.data)
    elif args.task=="third":
        result=third_values(args.family)
    else:
        result=check(args.data,args.archives,args.middle,args.third)
    args.out.write_text(json.dumps(result,separators=(",",":"))+"\n")
    print(args.task,len(result))
