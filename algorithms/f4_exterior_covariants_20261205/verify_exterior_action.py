"""Compare all rational exterior source and differential values with their independent reductions."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

from exterior_action import FIRST_MARK, SEED, chosen_rule
from traces import P, SECTORS

HERE=Path(__file__).resolve().parent


def verify(data, replays, write):
    archive=data/"exterior-action.json.gz"
    certificate=data/"exterior-action.json"
    stored={} if write else json.loads(gzip.decompress(archive.read_bytes()))
    saved_checks={} if write else json.loads(certificate.read_bytes())
    all_rows,checks={},{}
    for (shape,parity),dimension in SECTORS.items():
        name=shape+("-sym" if parity==1 else "-alt")
        raw=(data/(name+".json.gz")).read_bytes()
        bank=json.loads(gzip.decompress(raw))
        if len(bank["recipes"])!=dimension:
            raise ArithmeticError("A source bank is incomplete")
        component,_=chosen_rule(bank)
        residual=[[2,3],[1,2]][component]
        all_rows[name]=[None]*dimension
        checks[name]={"packet":sha256(raw).hexdigest(),"residual":residual}
        for kind in ("traces","graphs"):
            ids=[i for i,rec in enumerate(bank["recipes"]) if ("arms" in rec)==(kind=="traces")]
            pin={"packet":sha256(raw).hexdigest(),"seed":SEED,"kind":kind,"residual":residual}
            if replays is not None:
                packets=[json.loads((replays/f"{tag}-two-{name}-{kind}.json").read_bytes())
                         for tag in ("exact","check")]
                for packet in packets:
                    if any(packet[key]!=v for key,v in pin.items()) or set(packet["values"])!=set(map(str,ids)):
                        raise ArithmeticError("A native evaluation is incomplete or has a different assignment")
            digest=sha256()
            nonzero=[0,0]
            for i in ids:
                pair=packets[0]["values"][str(i)] if replays is not None else stored[name][i]
                if len(pair)!=2:
                    raise ArithmeticError("Each native representative requires two exact values")
                vals=[Fraction(v) for v in pair]
                reduced=[v.numerator*pow(v.denominator,-1,P)%P for v in vals]
                if replays is not None and reduced!=packets[1]["values"][str(i)]:
                    raise ArithmeticError(("Independent source or action mismatch",name,i,pair,reduced))
                for j,v in enumerate(vals):
                    nonzero[j]+=int(v!=0)
                digest.update(bytes(str(i)+","+str(reduced[0])+","+str(reduced[1])+"\n","ascii"))
                all_rows[name][i]=pair
            checks[name][kind]={"rows":len(ids),"nonzero":nonzero,"independent_reductions_sha256":digest.hexdigest()}
        if any(v is None for v in all_rows[name]):
            raise ArithmeticError("The reconstructed exterior table has a missing row")
    n=sum(map(len,all_rows.values()))
    if n!=9103:
        raise ArithmeticError("The full two-second-jet source has 9103 rows")
    result={"seed":SEED,"prime":P,"first_mark":FIRST_MARK,"native_rows":n,
            "rational_source_and_image_values":2*n,"sectors":checks}
    result=json.loads(json.dumps(result))
    if write:
        if replays is None:
            raise ValueError("Reconstruct both exact and independent tables before writing")
        archive.write_bytes(gzip.compress(json.dumps(all_rows,separators=(",",":")).encode(),mtime=0))
        result["table_sha256"]=sha256(archive.read_bytes()).hexdigest()
        certificate.write_text(json.dumps(result,indent=2)+"\n")
    else:
        result["table_sha256"]=sha256(archive.read_bytes()).hexdigest()
        if saved_checks!=result or stored!=all_rows:
            raise ArithmeticError("The published exact exterior data changed")
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=HERE/"data")
    ap.add_argument("--replays",type=Path)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    out=verify(args.data,args.replays,args.write)
    print(json.dumps({k:v for k,v in out.items() if k!="sectors"}))
