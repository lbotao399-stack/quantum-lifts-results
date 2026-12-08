"""Resolve the upper spin rows of the full level through the balanced ordinary weight."""
import argparse
import json
from pathlib import Path

from review_three import dimensions, image, products, weight_multiplicity
from three_flavour_products import ordinary_dimensions, proper_products
from three_flavours import boundary
from two_flavours import PRIME, native


def run(repository, libraries, chars, lowest, out, points):
    group,level = chars["group"],chars["level"]
    if level%6 or lowest < 1:
        raise ValueError("Supply a level with integral balanced weight and a positive spin floor")
    weight = (level//6,)*3
    native(repository,libraries,group,0,1,0,0)
    pieces = ordinary_dimensions(chars,weight)
    dims = [sum(v.values()) for v in pieces]
    rows = []
    incoming = 0
    for spin in range(len(dims)-1,lowest-1,-1):
        proper = proper_products(group,weight,spin,points,2026120601+spin)
        target = min(dims[spin]-incoming-len(proper["witnesses"]),dims[spin-1])
        if target < 0:
            raise ArithmeticError("The known boundaries and products exceed the original source")
        result = boundary(repository,libraries,group,weight,spin,pieces[spin-1],target) if target else None
        outgoing = len(result["witnesses"]) if result else 0
        rows.append(dict(spin=spin,products=proper,outgoing=result,cohomology_upper=dims[spin]-incoming-outgoing))
        print(group,spin,dims[spin],outgoing,incoming,len(proper["witnesses"]),flush=True)
        incoming = outgoing
    out.write_text(json.dumps(dict(group=group,level=level,weight=weight,prime=PRIME,
                                   dimensions=dims,rows=rows),separators=(",",":"))+"\n")


def review(repository,libraries,chars,packet):
    group,level,weight = packet["group"],packet["level"],packet["weight"]
    if chars["level"]!=level or chars["group"]!=group or weight!=[level//6]*3 or sum(weight)*2!=level or packet["prime"]!=PRIME:
        raise ValueError("Invalid balanced block")
    native(repository,libraries,group,0,1,0,0)
    dims = dimensions(repository,group,level,weight)
    if dims!=packet["dimensions"]:
        raise ArithmeticError("Balanced ordinary-weight character mismatch")
    multiplicities = []
    for col in chars["columns"]:
        a,b,c = col["weight"]
        expected = min(a-b,b-c)+1
        if expected <= 0 or weight_multiplicity((a,b,c),weight)!=expected:
            raise ArithmeticError("A highest weight is missing from the balanced block")
        multiplicities.append(expected)
    incoming = entries = 0
    results = []
    for spin,row in zip(range(len(dims)-1,-1,-1),packet["rows"],strict=False):
        if spin!=row["spin"] or row["products"]["spin"]!=spin:
            raise ValueError("Incomplete upper spin interval")
        lower = products(group,weight,row["products"])
        if row["outgoing"] is None:
            outgoing,checked = 0,0
        else:
            if row["outgoing"]["spin"]!=spin:
                raise ValueError("Wrong outgoing differential")
            outgoing,checked = image(packet,row["outgoing"],repository,libraries)
        upper = dims[spin]-incoming-outgoing
        if not lower<=upper or upper!=row["cohomology_upper"]:
            raise ArithmeticError("The native image and proper products contradict the character")
        results.append(dict(spin=spin,dimension=dims[spin],incoming=incoming,outgoing=outgoing,
                            cohomology_upper=upper,proper_lower=lower,complete=(lower==upper)))
        incoming=outgoing
        entries+=checked
        print(group,spin,checked,lower,upper,flush=True)
    if not results or len(packet["rows"])!=len(results):
        raise ValueError("Invalid upper spin inventory")
    return dict(group=group,level=level,weight=weight,rows=results,checked_entries=entries,
                number_of_flavour_columns=len(multiplicities),balanced_weight_multiplicities=multiplicities)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("run","review"))
    for key in ("repository","libraries","characters","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    parser.add_argument("--lowest",type=int,default=8)
    parser.add_argument("--points",type=int,default=12)
    parser.add_argument("--packet",type=Path)
    a=parser.parse_args()
    chars=json.loads(a.characters.read_bytes())
    repository,libraries=a.repository.resolve(),a.libraries.resolve()
    if a.mode=="run":
        run(repository,libraries,chars,a.lowest,a.out,a.points)
    else:
        if not a.packet:
            parser.error("--packet is required for review")
        receipt=review(repository,libraries,chars,json.loads(a.packet.read_bytes()))
        a.out.write_text(json.dumps(receipt,indent=2)+"\n")
