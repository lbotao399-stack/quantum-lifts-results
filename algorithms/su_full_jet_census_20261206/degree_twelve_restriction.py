"""Locate the Cartan kernel of the derivative-free Taylor summands at degree twelve."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

from balanced_bmn_cartan import digest
from bmn_sources import SOURCE_BLOBS, flavour_character, highest_columns, native_factors, weight_multiplicity
from bmn_taylor_descendants import highest_counts, projected_multiplicity, restrict_character
from frontier import CUTOFFS, blocks
from low_levels import native
from orbit_level import dimensions
from review_cartan_dressings import CoordinateCheck
from review_cartan_level_span import check_column, inventories, recipes
from review_dressing_coefficients import rational_rank
from review_orbit_level import THEOREM_SHA256
from schur_characters import branching, transpose


def full_image(archive, n, w, length):
    """Expand every proper product at this length on all independent diagonal entries."""
    letters = [(0,0,t) for k in range(1,4) for t in combinations(range(3),k)]
    check = CoordinateCheck(archive,n,w,letters)
    sizes = inventories(archive,n,w)
    parity = (-1)**length
    monomials, columns = {}, []
    try:
        for label in recipes(sizes,w,length,parity):
            if len(label) != 8:
                raise ValueError("A derivative-free degree has no holomorphic translation parent")
            poly = check.selected_vector(label,length,parity)
            columns.append({monomials.setdefault(key,len(monomials)):c for key,c in poly.items()})
        return dict(length=length,all_products=len(columns),monomial_rows=len(monomials),
                    rational_rank=rational_rank(columns,len(monomials)))
    finally:
        for method in (check.representative,check.vector,check.sector,check.evaluate,check.trace):
            method.cache_clear()


def calculate(repository, data, n, source, parents, certificates):
    native(repository)
    parent_file = data/f"su{n}-level20-parents-review.json"
    parent = json.loads(parent_file.read_bytes())
    cochain_file = data/f"su{n}-cochains.csv.gz"
    earlier = json.loads((data/f"su{n}-level19-parents-review.json").read_bytes())
    factors = json.loads((data/f"su{n}-through17-review.json").read_bytes())
    if ((parent["colours"],parent["through"],parent["representative_sha256"]) != (n,20,digest(parents))
            or parent["previous_sha256"] != earlier["representative_sha256"]
            or parent["factors_sha256"] != factors["sha256"]
            or parent["span_sha256"] != digest(data/f"su{n}-level20-span.zip")
            or parent["review_sha256"] != digest(data/f"su{n}-level20-span-review.json")
            or digest(repository/"algorithms/perturbative_cartan_targets.md") != THEOREM_SHA256):
        raise ValueError("The complete parent basis, its inputs or the Cartan theorem differ")
    highest = {v:rows for v,rows in highest_columns(source,n).items() if sum(v) == 12}
    factors_by_charge = native_factors(repository, n)
    if not factors_by_charge or max(sum(v) for v, _ in factors_by_charge) > n+2:
        raise ArithmeticError("The native single-graviton degree bound differs")
    cochains = dimensions(data,n,24)
    pins = dict(base_sha256=digest(parents),character_sha256=digest(cochain_file))
    controls, missing = [], {}
    with ZipFile(parents) as archive:
        for path in certificates:
            record = json.loads(path.read_bytes())
            w = tuple(record["weight"])
            if (w in missing or record["colours"] != n or record["inputs"] != pins
                    or w[:2] != (0,0) or sum(w) != 12):
                raise ValueError("Repeated or inconsistent derivative-free certificate")
            counts = check_column(archive,n,w,cochains[w],record,allow_partial=True)
            sectors = {s["length"]:s for s in record["nonzero_sectors"]}
            loss, lengths, exact = {}, [], []
            for y in range(13):
                spin = 12-y
                total = [0]*6
                for v,rows in highest.items():
                    m = weight_multiplicity(v,w[2:])
                    if m != flavour_character(v)[w[2:]] or m != branching(w).get(transpose(v),0):
                        raise ArithmeticError("The derivative-free weight multiplicities disagree")
                    if spin < len(rows):
                        for i,c in enumerate(rows[spin]):
                            total[i] += m*c
                dim,outgoing,incoming,joint,h,gravitons = total
                if (dim != sum(cochains[w][y,p][1] for p in (-1,1)) or dim-incoming-outgoing != h
                        or h != joint-incoming or h != gravitons):
                    raise ArithmeticError("Invalid native cohomology or graviton-product upper bound")
                sector = sectors.get(y,{})
                rank = sector.get("dimension",0)
                if not 0 <= rank <= h or (sector and (rank != sector["products"] or sector["translations"])):
                    raise ArithmeticError("Invalid projected proper-product dimension")
                if rank < h:
                    check = full_image(archive,n,w,y)
                    if check["rational_rank"] != rank:
                        raise ArithmeticError("The selected minor misses a rational Cartan image")
                    exact.append(check)
                    loss[y] = h-rank
                lengths.append(dict(length=y,finite=dim,incoming=incoming,outgoing=outgoing,
                                    cohomology=h,cartan_rank=rank))
            if sum(r["cartan_rank"] for r in lengths) != counts["dimension"]:
                raise ArithmeticError("The replayed ranks fail to reproduce the product sum")
            missing[w] = loss
            controls.append(dict(weight=w,certificate_sha256=digest(path),lengths=lengths,full_image=exact))
    balanced = (0,0,4,4,4)
    if set(branching(balanced)) != {transpose(v) for v in highest} or balanced not in missing:
        raise ValueError("The balanced charge must detect every narrow Taylor diagram")
    kernel = []
    for y,loss in missing[balanced].items():
        possible = [transpose(v) for v,rows in highest.items() if 12-y < len(rows) and rows[12-y][4]
                    and all(weight_multiplicity(v,w[2:]) <= gap.get(y,0) for w,gap in missing.items())]
        if len(possible) != 1 or branching(balanced)[possible[0]] != 1:
            raise ValueError("The independent charge witnesses have not isolated the Cartan kernel")
        kernel.append(dict(length=y,diagram=possible[0],copies=loss))
    for w,loss in missing.items():
        recovered = Counter()
        for s in kernel:
            recovered[s["length"]] += s["copies"]*branching(w).get(s["diagram"],0)
        if recovered != Counter(loss):
            raise ArithmeticError("The kernel character disagrees with a native charge")

    bmn_file = data/f"su{n}-bmn-taylor.json"
    hook_file = data/f"su{n}-taylor-hooks.json"
    previous_file = data/f"su{n}-full-window-hooks.json"
    bmn,hooks,previous = [json.loads(f.read_bytes()) for f in (bmn_file,hook_file,previous_file)]
    if (hooks["upstream_git_blob"] != SOURCE_BLOBS[n] or bmn["bmn_sha256"] != digest(data/f"su{n}-bmn-sources.json")
            or bmn["forward_shear_proof_sha256"] != digest(repository/"algorithms/su3_j30_classical_ranks/bmn_return/README.md")
            or previous["input_sha256"][hook_file.name] != digest(hook_file)
            or previous["theorem_sha256"] != THEOREM_SHA256):
        raise ValueError("The all-order completions or earlier disjoint count changed")
    charges = sorted({r[2:7] for r in blocks(n,CUTOFFS[n]) if sum(r[2:7]) == 12})
    closed, weights = Counter(), {}
    for w in charges:
        j = 24+sum(w[:2])
        coeffs = branching(w)
        for v,rows in highest.items():
            m = projected_multiplicity(v,w)
            if m != coeffs.get(transpose(v),0):
                raise ArithmeticError("The polarized weight character disagrees with strip addition")
            closed[j] += m*sum(row[4] for row in rows)
        weights[w] = Counter()
        for item in kernel:
            weights[w][item["length"]] += item["copies"]*coeffs.get(item["diagram"],0)
    rotation = highest_counts(weights)
    back = restrict_character(rotation)
    if any(Counter(back[w]) != weights[w] for w in charges):
        raise ArithmeticError("The rotation components do not reproduce the ordinary kernel weights")
    at_risk, channels = Counter(), []
    for w,gaps in sorted(rotation.items()):
        parents_allowed = [(r,(w[0]-r,w[1]-r,*(i+r for i in w[2:])))
                           for r in range(1,w[1]+1) if w[:2] != (r,r)]
        if not parents_allowed or not sum(gaps.values()):
            continue
        size = (w[0]-w[1]+1)*sum(flavour_character(w[2:]).values())
        at_risk[24+sum(w[:2])] += size*sum(gaps.values())
        channels.append(dict(target=w,lengths={str(y):m for y,m in gaps.items() if m},
                             rotation_dimension=size,possible_sources=parents_allowed))
    lower = sum(closed.values())-sum(at_risk.values())
    old = hooks["incoming_bounds"]["12"]
    prior = old["previous_bmn_lower"] - old["previous_maximal_lower"] + old["maximal_classes"] + old["additional_bmn_lower"]
    if sum(closed.values()) != old["bmn_closed"] or sum(closed.values()) != bmn["by_degree"]["12"]["closed"] or lower < prior:
        raise ArithmeticError("The old and new narrow contributions do not reconcile")
    return dict(colours=n,degree=12,cutoff=CUTOFFS[n],upstream_git_blob=SOURCE_BLOBS[n],
                theorem_sha256=THEOREM_SHA256,input_sha256={p.name:digest(p) for p in
                (parent_file,cochain_file,bmn_file,hook_file,previous_file,*certificates)},
                native=controls,narrow_diagrams=len(highest),registered_charges=len(charges),kernel=kernel,
                total_kernel_weights=sum(sum(v.values()) for v in weights.values()),possible_incoming=channels,
                narrow_closed_by_level=dict(sorted(closed.items())),possible_loss_by_level=dict(sorted(at_risk.items())),
                narrow_closed=sum(closed.values()),narrow_permanent_lower=lower,previous_narrow_lower=prior,
                increase=lower-prior,full_window_permanent_lower=previous["full_window_permanent_lower"]+lower-prior)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    for name in ("repository","source","parents"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--minors",type=Path,nargs="+",required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a = p.parse_args()
    result = calculate(a.repository.resolve(),a.data,a.colours,a.source,a.parents,a.minors)
    payload = (json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(payload)
    elif a.verify.read_bytes() != payload:
        raise ArithmeticError("The degree-twelve restriction certificate differs")
    print(a.colours,result["narrow_closed"],result["narrow_permanent_lower"],result["full_window_permanent_lower"])
