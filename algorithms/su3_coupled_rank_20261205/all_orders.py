"""Certify the native sizes and ranks entering the rational R-007 four-correction fibre."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from verify import CLASSICAL, HERE, pinned, rank_profile


def checked(entry, field, height, width):
    d=entry["data"]
    if sha256((json.dumps(d,separators=(",",":"))+"\n").encode()).hexdigest()!=entry["sha256"]:
        raise ValueError("Native minor digest changed")
    m=d[field]
    if not 0<m["det"]<d["prime"]:
        raise ValueError("The characteristic-zero lower bound lacks a modular unit")
    for key,bound in (("rows",height),("columns",width)):
        v=m[key]
        if len(v)!=m["rank"] or len(set(v))!=len(v) or any(not 0<=i<bound for i in v):
            raise ValueError("Invalid independent minor coordinates")
    return m["rank"]


def all_orders(repo):
    first_two=rank_profile(repo)
    archive=json.loads(gzip.decompress(pinned(repo,CLASSICAL+"instanton_probe/outgoing_minors.json.gz")))
    replay=json.loads((HERE/"data/terminal-replay.json").read_bytes())
    ranks={}
    for name,k,l in (("t3-7",3,7),("t3-8",3,8),("t4-5",4,5),("t4-in",4,6),("t4-out",4,7),
                     ("t4-8",4,8),("t4-in-second",4,6),("t4-out-second",4,7)):
        entry=archive[name]
        d=entry["data"]
        if (d["gauge"]!="SU3" or d["sector"]!=[7-k,4-k,4-k,k,k] or d["length"]!=l
                or d["mode"]!="C_odd_projected_classical_image" or d["j"]!=30):
            raise ValueError("Incorrect native correction grade")
        ranks[name]=checked(entry,"minor",d["odd_target"],d["odd_source"])
        if replay[name] != ranks[name]:
            raise ArithmeticError("Native replay differs in "+name)
    third=archive["t3-7"]["data"]
    fourth=archive["t4-in"]["data"]
    if (third["odd_target"]!=archive["t3-8"]["data"]["odd_source"]
            or ranks["t3-7"]+ranks["t3-8"]!=third["odd_target"]):
        raise ArithmeticError("The third-order target has an unresolved classical cycle")
    if (ranks["t4-in"]!=ranks["t4-in-second"] or ranks["t4-out"]!=ranks["t4-out-second"]
            or archive["t4-5"]["data"]["odd_target"]!=fourth["odd_source"]
            or fourth["odd_target"]!=archive["t4-out"]["data"]["odd_source"]
            or archive["t4-out"]["data"]["odd_target"]!=archive["t4-8"]["data"]["odd_source"]
            or ranks["t4-5"]+ranks["t4-in"]!=fourth["odd_source"]
            or ranks["t4-out"]+ranks["t4-8"]!=archive["t4-8"]["data"]["odd_source"]):
        raise ArithmeticError("The two neighbours do not fix the fourth-order classical ranks")
    for name in ("t4-stacked","t4-stacked-second"):
        entry=archive[name]
        d=entry["data"]
        if (d["gauge"]!="SU3" or d["j"]!=30 or d["sector"]!=[3,0,0,4,4] or d["length"]!=7
                or d["mode"]!="classical_Cartan_kernel" or d["cochains"]!=fourth["full_target"]):
            raise ValueError("Incorrect final Cartan block")
        inc=checked(entry,"incoming",d["cochains"],d["parent"])
        stack=checked(entry,"outgoing_and_Cartan",d["stacked_rows"],d["cochains"])
        if [inc,stack] != [replay[name][0],replay[name][2]] or inc+stack!=d["cochains"]:
            raise ArithmeticError("A final Cartan-null class remains possible")
    for name in ("t4-in","t4-out","t4-stacked"):
        if archive[name]["data"]["prime"] == archive[name+"-second"]["data"]["prime"]:
            raise ArithmeticError("The independent endpoint primes coincide")
    sources=first_two["native_coordinates"]+[third["odd_source"],fourth["odd_source"]]
    images=[first_two["first_Q0_rank"],first_two["second_Q0_rank"],ranks["t3-7"],ranks["t4-in"]]
    free=[n-r for n,r in zip(sources,images,strict=True)]
    return {"source":"R-007","relative_complex":True,"leading_flavour_degrees":[7,4,4],
            "largest_allowed_order":min(7,4,4),"domain_dimensions":sources,
            "equation_dimensions":[34430,63983,third["odd_target"],fourth["odd_target"]],
            "classical_incoming_ranks":images,"successive_affine_fibre_dimensions":free,
            "third_target_classical_cohomology":third["odd_target"]-ranks["t3-7"]-ranks["t3-8"],
            "fourth_target_classical_cohomology":fourth["odd_target"]-ranks["t4-in"]-ranks["t4-out"],
            "fourth_target_Cartan_null_cohomology":0,"fourth_homogeneous_exact_directions":ranks["t4-5"],
            "total_correction_variables":sum(sources),"joint_rational_rank":sum(images),
            "all_order_affine_dimension_before_exact_quotient":sum(free)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,default=HERE)
    p.add_argument("--write",type=Path)
    a=p.parse_args()
    report=all_orders(a.repository)
    out=json.dumps(report,indent=2)+"\n"
    if a.write:
        a.write.write_text(out)
    elif report!=json.loads((HERE/"data/all-orders.json").read_bytes()):
        raise ArithmeticError("The complete rational affine dimensions changed")
    print(out,end="")
