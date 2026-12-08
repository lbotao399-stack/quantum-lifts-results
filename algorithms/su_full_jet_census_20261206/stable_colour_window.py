"""Recover the stable-colour image and proper-product quotient in certified Taylor sectors."""
import argparse
from collections import Counter, defaultdict
from functools import cache
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, highest_columns
from degree_ten_census import digest, read
from frontier import CUTOFFS
from schur_characters import branching, partitions, transpose


def contained(part, whole):
    return len(part) <= len(whole) and all(x <= y for x, y in zip(part, whole))


def calculate(data, n, source, charges, faces=None, previous_charges=()):
    pins = {}

    def packet(path):
        pins[path.name] = digest(path)
        return read(path)

    def reviewed(path, field="packet_sha256"):
        item = packet(path)
        if packet(path.with_name(path.stem+"-review.json"))[field] != pins[path.name]:
            raise ValueError(("Review belongs to another packet", path.name))
        return item

    cutoff = CUTOFFS[n]
    products = reviewed(data/f"su{n}-mixed-product-window.json")
    dimensions = reviewed(charges)
    prior = packet(data/f"su{n}-bmn-sources.json")
    hooks = packet(data/"one-direction-review.json")
    if (products["colours"] != n or dimensions["colours"] != n
            or products["cutoff"] != cutoff or dimensions["cutoff"] != cutoff
            or prior["upstream_git_blob"] != SOURCE_BLOBS[n]
            or not any(r["colours"] == n for r in hooks)):
        raise ValueError("The colour, Taylor window or current-algebra source differs")
    proper = {tuple(s): k for s,k in products["diagram_codimensions"]}
    graviton_faces = set()
    ordinary = {tuple(w): h for w,h,_ in dimensions["exact_ordinary_charges"]}
    charge_reviews = {(pins[charges.name], pins[charges.stem+"-review.json"])}
    for path in previous_charges:
        if path.name in pins:
            raise ValueError("Duplicate charge table")
        previous = reviewed(path)
        if (previous["colours"] != n or previous["cutoff"] != cutoff
                or previous["derivative_free_blob"] != SOURCE_BLOBS[n]
                or any(ordinary.get(tuple(w)) != h for w,h,_ in previous["exact_ordinary_charges"])):
            raise ValueError("An earlier charge table is not included in this classical census")
        charge_reviews.add((pins[path.name], pins[path.stem+"-review.json"]))
    face_paths = [faces] if isinstance(faces, Path) else (faces or [])
    for path in face_paths:
        if path.name in pins:
            raise ValueError("Duplicate product certificate name")
        measured = reviewed(path)
        receipt = read(path.with_name(path.stem+"-review.json"))
        if (measured["colours"] != n or measured["derivative_free_blob"] != SOURCE_BLOBS[n]
                or receipt["colours"] != n
                or (receipt["charges_sha256"],receipt["charge_review_sha256"]) not in charge_reviews):
            raise ValueError("The product-face review uses a different native charge calculation")
        for face, check in zip(measured["faces"],receipt["faces"],strict=True):
            w = tuple(face["weight"])
            rank = sum(len(block["products"]) for block in face["lengths"])
            kernel = face.get("proper_products_in_cartan_kernel")
            if kernel is not None:
                if check.get("independent_kernel_products") != {"length":kernel["length"],"rank":kernel["multiplicity"]}:
                    raise ArithmeticError("Missing independent kernel calculation")
                rank += kernel["multiplicity"]
            if list(w)!=check["weight"] or rank!=check["dimension"] or rank!=ordinary[w]:
                raise ArithmeticError(("The reviewed product rank does not exhaust this weight",w))
            for shape in branching(w):
                if proper.setdefault(shape,0) != 0:
                    raise ArithmeticError("A saturated face contains a known indecomposable")
                graviton_faces.add(shape)
    bmn = highest_columns(source,n)
    derivative_free = {}
    for theta, rows in sorted(bmn.items(), key=lambda entry:sum(entry[0])):
        shape = transpose(theta)
        degree = sum(shape)
        excess = sum(row[4]-row[5] for row in rows)
        if not excess:
            derivative_free[shape] = 0
        elif degree > n+2 and all(row[4] == row[5] for parent, records in bmn.items()
                                   if sum(parent) <= degree-2 for row in records):
            # All smaller derivative-free factors lift as products of gravitons.
            # A graviton of this total degree is itself a proper product.
            if len(shape) < 2 or shape[1] == 1:
                raise ValueError("The non-graviton test needs a non-hook")
            derivative_free[shape] = excess
            if proper.setdefault(shape,excess) != excess:
                raise ArithmeticError("The derivative-free product deficit differs")

    explicit = {}
    if n == 4:
        rectangle = packet(data/"su4-pure-all-lengths.json")
        native = packet(data/"su4-pure-rational-cycle-review.json")
        shape = tuple(rectangle["diagram"])
        if (shape != (6,6) or native["length"] != 9 or any(v for _,_,v in native["proper_negative"])
                or any(r["dimension"]-r["incoming"]-r["outgoing"]
                       != r["products_of_translated_traces"]+r["primitive"] for r in rectangle["by_length"])):
            raise ArithmeticError("The nine-letter rectangle or its complement differs")
        explicit[shape] = sum(r["primitive"] for r in rectangle["by_length"])
        if explicit[shape] != 1 or proper.setdefault(shape,1) != 1:
            raise ArithmeticError("Unexpected four-colour rectangle multiplicity")

    stable_defect, uncertain = {}, []
    for degree in range(1,cutoff//2+1):
        for shape in partitions(degree):
            if len(shape)>2 and shape[2]>3:
                continue
            if len(shape)==1 or shape[1]==1 or shape in graviton_faces:
                # Hooks and the measured product faces have stable trace representatives.
                deficit = 0
            elif shape in derivative_free:
                deficit = derivative_free[shape]
            elif shape in explicit:
                deficit = explicit[shape]
            elif shape in proper and not any(sum(s)<=degree-2 and contained(s,shape) for s in uncertain):
                # Every eligible proper factor lifts. Stable connected traces have hook type only.
                deficit = proper[shape]
            else:
                deficit = None
            if deficit is not None:
                stable_defect[shape] = deficit
            if deficit != 0:
                uncertain.append(shape)

    @cache
    def codimension(weight):
        if min(weight)<0 or not any(weight):
            return 0
        types = branching(weight)
        if types.keys()<=proper.keys():
            return sum(m*proper[s] for s,m in types.items())
        return None

    classical = {tuple(w):h for w,h,_ in dimensions["exact_ordinary_charges"] if any(w)}
    if len(classical)+1 != dimensions["totals"]["exact_classical_charges"]:
        raise ValueError("The classical inventory has repeated charges or omits the vacuum")
    rows, levels, degrees = [], defaultdict(Counter), defaultdict(Counter)
    for w,h in sorted(classical.items()):
        types = branching(w)
        if not types.keys()<=stable_defect.keys():
            continue
        defect = sum(m*stable_defect[s] for s,m in types.items())
        q, j = sum(w), 2*sum(w)+sum(w[:2])
        k = codimension(w)
        rank, joint = None, None
        if k is not None:
            rank = h-k
            if k == 0:
                joint = 0
            else:
                parents = [codimension((w[0]-a,w[1]-b,*w[2:])) for a,b in ((1,0),(0,1),(1,1))]
                if None not in parents:
                    joint = k-parents[0]-parents[1]+parents[2]
        if not 0 <= defect <= h or (rank is not None and not 0 <= rank <= h) or (
                joint is not None and not 0 <= joint <= k):
            raise ArithmeticError(("Inconsistent finite-colour dimensions", w))
        rows.append([w,h,h-defect,defect,rank,joint])
        for counts in (levels[j], degrees[q]):
            counts.update(charges=1, nonzero_charges=int(h>0), dimension=h, stable=h-defect,
                          fortuitous=defect, nonzero_with_products=int(h>0 and rank is not None),
                          dimension_with_products=h if rank is not None else 0)
    return dict(colours=n,cutoff=cutoff,input_sha256=pins,derivative_free_blob=SOURCE_BLOBS[n],
                diagram_fortuity=[[s,k] for s,k in sorted(stable_defect.items())],
                diagram_product_quotients=[[s,k] for s,k in sorted(proper.items())],
                levels=dict(sorted(levels.items())),degrees=dict(sorted(degrees.items())),
                total=sum(levels.values(),Counter()),
                columns=["weight","classical","stable_image","fortuitous","proper_products","quotient_after_products_and_dotted_translations"],
                charges=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--faces",type=Path,action="append",help="Include a reviewed graviton-product packet (repeatable)")
    p.add_argument("--previous-charges",type=Path,action="append",default=[],
                   help="Earlier reviewed charge table used for a supplied product packet (repeatable)")
    for name in ("source","charges"):
        p.add_argument("--"+name,type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=calculate(a.data,a.colours,a.source,a.charges,a.faces,a.previous_charges)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The stable-colour inventory differs")
    print(result["total"])
