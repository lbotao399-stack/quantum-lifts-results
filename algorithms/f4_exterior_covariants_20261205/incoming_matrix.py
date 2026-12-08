"""Assemble every native Q0 image in a single injective middle evaluation frame."""
import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from determinant_image import matrix
from image_flavour import exterior_coefficients, third_coefficients
from traces import P
from covariants import FIRST_SEED, IncrementalRank

HERE=Path(__file__).resolve().parent
MIDDLE=HERE.parent/"f4_third_jet_injection_20261205"/"data"
SEEDS=list(range(FIRST_SEED,FIRST_SEED+46))
FAMILIES=("third-3332","third-4331","3322-sym","4222-alt","433-sym","442-alt","3331-alt","3331-sym",
          "4321-alt","4321-sym")


def source(name,data):
    return (MIDDLE if name.startswith("third-") else data)/(name+".json.gz")


def middle_frame():
    cols=[]
    det=1
    for shape,n in (("4431",1851),("4332",1869)):
        b=json.loads(gzip.decompress((MIDDLE/f"middle-{shape}.json.gz").read_bytes()))
        if b["seeds"]!=SEEDS or len(b["pivots"])!=n or len(set(b["pivots"]))!=n:
            raise ArithmeticError("Incompatible original middle-frame coordinates")
        minor=int(matrix(np.asarray(b["rows"],dtype=np.uint16)[:,b["pivots"]]).det())
        if not minor or minor!=b["determinant"]:
            raise ArithmeticError("A middle colour minor failed")
        det=det*pow(4,n,P)*minor%P
        cols.append(np.asarray(b["pivots"]))
    if det!=833:
        raise ArithmeticError("The two resolved native middle coefficients are not a common frame")
    return cols


def checked_array(arr,shape):
    if arr.shape!=shape or arr.dtype!=np.dtype("uint16") or int(arr.max(initial=0))>=P:
        raise ArithmeticError("Invalid native image residues")
    return arr


def assemble(name,data,folder,trace_source):
    raw=source(name,data).read_bytes()
    bank=json.loads(gzip.decompress(raw))
    third=name.startswith("third-")
    trace_key="traces" if third else "arms"
    n=len(bank["recipes"])
    colour_cols=middle_frame()
    out=np.zeros((n,3720),dtype=np.uint16)
    all_cols=np.concatenate((colour_cols[0],46*52+colour_cols[1]))
    pin=sha256(raw).hexdigest()
    trace_pin=pin
    if trace_source is not None:
        prior=trace_source.read_bytes()
        ref=json.loads(gzip.decompress(prior))
        if (ref["shape"]!=bank["shape"] or ref["exchange"]!=bank["exchange"] or ref["heights"]!=bank["heights"]
                or [(i,r) for i,r in enumerate(ref["recipes"]) if trace_key in r] !=
                [(i,r) for i,r in enumerate(bank["recipes"]) if trace_key in r]):
            raise ArithmeticError("The preliminary trace packet has different native recipes")
        trace_pin=sha256(prior).hexdigest()
    def read_chunks(kind,prefix,key,reference):
        info=json.loads((folder/("inputs.json" if prefix=="trace" else kind+"-inputs.json")).read_bytes())
        if (not info["projected"] or info[key]!=reference or info["prime"]!=P or info["seeds"]!=SEEDS
                or ("marks" in info and info["marks"]!=[[2,3],[1,2]])):
            raise ArithmeticError("Rows were evaluated in different coordinates")
        seen=set()
        expected={i for i,r in enumerate(bank["recipes"]) if (trace_key in r)==(kind=="traces")}
        for f in sorted(folder.glob(prefix+"-[0-9][0-9][0-9][0-9].npz")):
            with np.load(f,allow_pickle=False) as values:
                rows=list(map(int,values["rows"]))
                if len(set(rows))!=len(rows) or set(rows)-expected or seen.intersection(rows):
                    raise ArithmeticError("Invalid, duplicate or misplaced native row")
                val=checked_array(values["values"],(len(rows),2,46,52))
                out[rows]=val.reshape(len(rows),-1)[:,all_cols]
                seen.update(rows)
        if seen!=expected:
            raise ArithmeticError(("Missing native rows",name,kind,len(expected-seen)))
    read_chunks("traces","traces" if third else "trace","packet" if third else "source_packet",trace_pin)
    if third:
        read_chunks("graphs","graphs","packet",pin)
        rules=third_coefficients(bank["shape"])
    else:
        info=json.loads((folder/"graph-inputs.json").read_bytes())
        if info!={"packet":pin,"first_seed":FIRST_SEED,"prime":P,"projected":True}:
            raise ArithmeticError("Graph image uses a different native resolution")
        groups=defaultdict(list)
        for i,rec in enumerate(bank["recipes"]):
            if "width" in rec:
                key={k:v for k,v in rec.items() if k not in ("arm","marked_arms","join")}
                groups[json.dumps(key,sort_keys=True)].append(i)
        by_seed=[np.flatnonzero((all_cols%(46*52))//52==j) for j in range(46)]
        for g,ids in enumerate(groups.values()):
            for j,selected in enumerate(by_seed):
                path=folder/f"graph-{g:03d}-{j:02d}.npz"
                with np.load(path,allow_pickle=False) as fields:
                    if fields["rows"].tolist()!=ids:
                        raise ArithmeticError("Original Albert rows changed order")
                    vals=checked_array(fields["values"],(len(ids),2,52))
                    pos=all_cols[selected]
                    out[np.ix_(ids,selected)]=vals[:,pos//(46*52),pos%52]
        rules=exterior_coefficients(bank["shape"],bank["exchange"])
    for rule,block in zip(rules,(out[:,:1851],out[:,1851:])):
        if not rule and np.any(block):
            raise ArithmeticError("A forbidden middle component was populated")
    return out


def ranks(data,archives,library):
    receipts={}
    blocks=[]
    rank=IncrementalRank(3720,library)
    row_start=0
    for name in FAMILIES:
        raw=source(name,data).read_bytes()
        n=len(json.loads(gzip.decompress(raw))["recipes"])
        contents=gzip.decompress((archives/(name+".u16.gz")).read_bytes())
        arr=np.frombuffer(contents,dtype="<u2").reshape(n,3720)
        if int(arr.max())>=P:
            raise ArithmeticError("Noncanonical native residue")
        blocks.append(arr)
        before=len(rank.pivots)
        for i in range(0,n,96):
            block=arr[i:i+96]
            rank.add(block,range(row_start+i,row_start+i+len(block)))
        row_start+=n
        receipts[name]={"source_sha256":sha256(raw).hexdigest(),"rows":n,"prior_rank":before,
                        "joint_rank":len(rank.pivots),"coordinates_sha256":sha256(contents).hexdigest()}
    arr=np.concatenate(blocks)
    if arr.shape!=(10007,3720):
        raise ArithmeticError("The incoming differential has missing or duplicated families")
    r=len(rank.pivots)
    if r>3017:
        raise ArithmeticError(("Incoming rank exceeds the classical kernel dimension",r))
    det=int(matrix(arr[np.ix_(rank.selected,rank.pivots)]).det())
    if not det or matrix(arr).rank()!=r:
        raise ArithmeticError("Independent finite-field elimination disagrees on the full native map")
    return {"prime":P,"seeds":SEEDS,"middle_minor":833,"shape":list(arr.shape),
            "native_coordinates":int(arr.size),"rank_mod_prime":r,"minor":det,
            "families":receipts,"rows":rank.selected,"columns":rank.pivots}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="task",required=True)
    a=sub.add_parser("assemble")
    a.add_argument("--family",choices=FAMILIES,required=True)
    a.add_argument("--data",type=Path,default=HERE/"data")
    a.add_argument("--checkpoint",type=Path,required=True)
    a.add_argument("--trace-source",type=Path)
    a.add_argument("--output",type=Path,required=True)
    r=sub.add_parser("rank")
    r.add_argument("--data",type=Path,default=HERE/"data")
    r.add_argument("--archives",type=Path,required=True)
    r.add_argument("--library",type=Path,required=True)
    r.add_argument("--write",type=Path)
    args=ap.parse_args()
    if args.task=="assemble":
        out=assemble(args.family,args.data,args.checkpoint,args.trace_source)
        encoded=out.astype("<u2",copy=False).tobytes()
        args.output.write_bytes(gzip.compress(encoded,compresslevel=5,mtime=0))
        print(args.family,out.shape,sha256(encoded).hexdigest())
    else:
        result=ranks(args.data,args.archives,args.library)
        if args.write:
            args.write.write_text(json.dumps(result,separators=(",",":"))+"\n")
        elif result!=json.loads((args.data/"incoming-ranks.json").read_bytes()):
            raise ArithmeticError("The published native rank certificate changed")
        print(json.dumps({k:v for k,v in result.items() if k not in ("seeds","rows","columns","families")}))
