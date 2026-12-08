"""Count all Taylor hooks in the frozen windows using two auxiliary one-direction levels."""
import argparse
from collections import Counter, defaultdict
import gzip
import csv
import json
from pathlib import Path

from current_algebra import monomials
from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from review_current_algebra import cartan_minor, hilbert
from review_orbit_level import THEOREM_SHA256
from schur_characters import branching
from taylor_hooks import multiplicity


def calculate(data, colours):
    cutoff = CUTOFFS[colours]
    old = data / f"su{colours}-taylor-hooks.json"
    counts = data / f"su{colours}-cochains.csv.gz"
    axes = data / "one-direction-review.json"
    earlier = read(old)
    if (earlier["cutoff"] != cutoff or earlier["colours"] != colours
            or earlier["theorem_sha256"] != THEOREM_SHA256
            or earlier["input_sha256"][axes.name] != digest(axes)
            or earlier["input_sha256"][counts.name] != digest(counts)):
        raise ValueError("The current-algebra certificate or registered domain changed")
    old_sectors = {(r["degree"], r["first_row"]): {
        (y,p): (h,products) for y,p,_,_,_,h,products in r["sectors"] if h
    } for r in earlier["hooks"]}
    pinned_minors = next(r for r in read(axes) if r["colours"] == colours)
    previous_faces = {tuple(row[:3]):row[3:] for row in pinned_minors["cartan_minors"]}
    previous_diagrams = {}
    paths = [old, counts, axes]
    if colours == 3:
        census = data / "su3-degree11-extended-census.json"
        image = data / "su3-degree11-image.json"
        full, extension = read(census), read(image)
        if (extension["input_sha256"][census.name] != digest(census)
                or any(len(s) == 1 or s[1] == 1 for s in extension["missing_at_level23"])):
            raise ValueError("The separate level-23 image bound overlaps a hook or uses another census")
        previous_diagrams = {tuple(r["diagram"]): (r["negative"],r["positive"]) for r in full["detected"]}
        prior = extension["full_window_permanent_lower"]
        paths.extend((census,image))
    else:
        ten = data / "su4-degree10-census.json"
        eleven = data / "su4-degree11-balanced.json"
        base, balanced = read(ten), read(eleven)
        if (balanced["wider_hook_permanent"] != earlier["by_degree"]["11"]["classes"]
                or base["previous_full_window_lower"] != earlier["combined_permanent_lower"]
                or balanced["cartan_theorem_sha256"] != THEOREM_SHA256):
            raise ValueError("The four-colour hook overlap differs")
        prior = base["full_window_permanent_lower"] + balanced["increase_over_hook_bound"]
        paths.extend((ten,eleven))

    native = defaultdict(list)
    with gzip.open(counts, "rt") as f:
        for row in csv.DictReader(f):
            if (row["Y"],row["C"]) != ("0","1"):
                continue
            w = tuple(int(row[k]) for k in ("n_plus","n_minus","theta_1","theta_2","theta_3"))
            if int(row["N"]) != colours or int(row["j"]) != 2*sum(w) + sum(w[:2]):
                raise ValueError("Inconsistent native charge")
            native[sum(w)].append(w)
    expected = {r[2:7] for r in blocks(colours,cutoff) if r[-2:] == (0,1)}
    if sorted(w for weights in native.values() for w in weights) != sorted(expected):
        raise ValueError("Incomplete or repeated ordinary charges")

    products = monomials(colours, cutoff+2)
    series = hilbert(colours, cutoff+2)
    fresh_minors, new_shapes = [], []
    by_degree, by_level = Counter(), Counter()
    product_total = 0
    for q in range(11, cutoff//2 + 1):
        weights = native[q]
        last_width = max(s[0] for w in weights for s in branching(w))
        if last_width > min(q, cutoff-2*q+3):
            raise ArithmeticError("The registered diagram exceeds the two-even, three-odd width bound")
        previous_h = [0]*(q+1)
        previous_products = [0]*(q+1)
        old_total = Counter()
        for width in range(1, last_width+1):
            a = width-1
            shape = (width,) + (1,)*(q-width)
            sectors = {}
            for y in range(q+1):
                face = products.get((a,q-a,y,(-1)**y), ())
                if len(face) != series[a,q-a,y]:
                    raise ArithmeticError("Exterior/polynomial Hilbert factors disagree with native trace products")
                h = len(face)-previous_h[y]
                proper = sum(len(term) >= 2 for term in face)-previous_products[y]
                # Direct alternating inversion via the Hilbert series and the single traces.
                alt_h = alt_ind = 0
                for i in range(width):
                    sign = (-1)**(width-i-1)
                    alt_h += sign*series[i,q-i,y]
                    if 2 <= y <= colours:
                        alt_ind += sign*(int(q-i == y) + int(i >= 1 and q-i == y-1))
                if (h, h-proper) != (alt_h, alt_ind) or not 0 <= proper <= h:
                    raise ArithmeticError("Invalid hook cohomology or proper-product dimension")
                previous_h[y], previous_products[y] = h, proper
                if face:
                    if 2*q+a > cutoff:
                        fresh_minors.append(cartan_minor(colours,a,q-a,y,face))
                    else:
                        size, _, det = previous_faces[a,q-a,y]
                        if size != len(face) or not 0 < det < pinned_minors["cartan_prime"]:
                            raise ArithmeticError("The earlier Cartan minor does not cover this face")
                if h:
                    sectors[y,(-1)**y] = h, proper
            if width <= 3:
                continue
            copies = {w:multiplicity(w,width) for w in weights}
            if any(m != branching(w).get(shape,0) for w,m in copies.items()):
                raise ArithmeticError("Exterior-power and strip characters disagree")
            dim = sum(h for h,_ in sectors.values())
            proper_dim = sum(h for _,h in sectors.values())
            if (q,width) in old_sectors:
                if sectors != old_sectors[q,width]:
                    raise ArithmeticError("An archived length or product rank changed")
                old_total.update(classes=dim*sum(copies.values()), proper_products=proper_dim*sum(copies.values()))
                continue
            if q == 11 and shape in previous_diagrams:
                parities = tuple(sum(h for (_,p),(h,_) in sectors.items() if p == parity) for parity in (-1,1))
                if parities != previous_diagrams[shape]:
                    raise ArithmeticError("The finite native degree-eleven witness and the face disagree")
                continue
            if not dim or not any(copies.values()):
                continue
            if any(y >= q for y,_ in sectors):
                raise ArithmeticError("A proposed increase overlaps the maximal-length result")
            weighted = dim*sum(copies.values())
            by_degree[q] += weighted
            product_total += proper_dim*sum(copies.values())
            for w,m in copies.items():
                if m:
                    by_level[2*q+sum(w[:2])] += m*dim
            new_shapes.append(dict(degree=q,first_row=width,sectors=[
                [y,p,h,b] for (y,p),(h,b) in sectors.items()],ordinary_multiplicity=sum(copies.values()),
                permanent=weighted,proper_products=proper_dim*sum(copies.values())))
        if old_total != Counter(earlier["by_degree"][str(q)]):
            raise ArithmeticError("The previous contribution at this Taylor degree differs")
    increase = sum(by_degree.values())
    if increase != sum(by_level.values()):
        raise ArithmeticError("Taylor and physical level sums differ")
    return dict(colours=colours,cutoff=cutoff,auxiliary_face_cutoff=cutoff+2,prime=pinned_minors["cartan_prime"],
                input_sha256={p.name:digest(p) for p in paths},theorem_sha256=THEOREM_SHA256,
                new_face_minors=fresh_minors,new_diagrams=new_shapes,additional_by_degree=dict(by_degree),
                additional_by_level=dict(sorted(by_level.items())),additional_permanent=increase,
                additional_proper_products=product_total,previous_full_window_lower=prior,
                full_window_permanent_lower=prior+increase)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours",type=int,choices=(3,4),required=True)
    destination = parser.add_mutually_exclusive_group(required=True)
    destination.add_argument("--out",type=Path)
    destination.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = calculate(args.data,args.colours)
    encoded = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(encoded)
    elif args.verify.read_bytes() != encoded:
        raise ArithmeticError("The full-window hook certificate differs")
    print(args.colours, result["additional_permanent"], result["full_window_permanent_lower"])
