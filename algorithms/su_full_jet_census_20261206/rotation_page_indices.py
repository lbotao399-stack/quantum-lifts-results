"""Euler bounds on the final formal page, by physical rotation type and conjugation."""
import argparse
from collections import Counter
from functools import cache
import json
from pathlib import Path

from bmn_taylor_descendants import flavour_character, restrict_character, weyl_shifts
from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from orbit_level import dominant
from polarized_cochains import polarized_column
from review_orbit_level import THEOREM_SHA256
from schur_characters import partitions, transpose
from schur_census import characters
from schur_survivors import parity_index


def sign(degree):
    return -1 if degree % 2 else 1


def permanent_diagrams(repository, data, n, full, one_dot_products=False):
    prefix = f"su{n}-"
    names = [prefix + s for s in ("cochains.csv.gz", "bmn-sources.json", "bmn-taylor.json",
                                   "taylor-hooks.json", "full-window-hooks.json",
                                   "degree12-restriction.json", "degree10-census.json")]
    if n == 3:
        names.append("su3-degree11-complete.json")
    paths = [data/name for name in names]
    if n == 4:
        paths.append(data/"su4-level23-four-rotations.json")
    pins = {p.name: digest(p) for p in paths}
    bmn, shear, hooks, extra, narrow, ten = [read(data/name) for name in names[1:7]]
    if (bmn["native_character_sha256"] != pins[names[0]] or shear["bmn_sha256"] != pins[names[1]]
            or shear["forward_shear_proof_sha256"] != digest(
                repository/"algorithms/su3_j30_classical_ranks/bmn_return/README.md")
            or ten["cartan_theorem_sha256"] != THEOREM_SHA256 or narrow["theorem_sha256"] != THEOREM_SHA256
            or digest(repository/"algorithms/perturbative_cartan_targets.md") != THEOREM_SHA256
            or any(narrow["input_sha256"][k] != pins[k] for k in (names[0], *names[2:5]))
            or extra["input_sha256"][names[3]] != pins[names[3]]
            or ten["degree_ten"]["diagram_count"] != len(ten["degree_ten"]["detected"])):
        raise ValueError("The finite character, formal Cartan theorem or closed source inputs differ")

    colour = colour_traces(repository)
    from exact_dims import character

    @cache
    def polarized(shape):
        values = [polarized_column(n, shape, y, colour, character) for y in range(sum(shape)+1)]
        return tuple(sum(p*sign(y)*v[p] for y,v in enumerate(values)) for p in (-1, 1))

    protected = {}
    for packet, field, index in ((hooks, "hooks", 5), (extra, "new_diagrams", 2)):
        for row in packet[field]:
            width, q = row["first_row"], row["degree"]
            shape = (width,) + (1,)*(q-width)
            if shape in protected:
                raise ValueError("Overlapping wide hook certificates")
            counts = Counter()
            for sector in row["sectors"]:
                y, p = sector[:2]
                h = sector[index]
                if h < 0 or h and p != sign(y):
                    raise ArithmeticError("A Cartan-detected sector has an incompatible conjugation parity")
                counts[p] += h
            protected[shape] = counts[-1], counts[1]

    omitted = {tuple(row["diagram"]) for row in narrow["kernel"]}
    partial = {}
    for q in ((12,) if n == 3 else (11, 12)):
        for shape in partitions(q):
            if shape[0] <= 3 and (q != 12 or shape not in omitted):
                protected[shape] = polarized(shape)
    if n == 4:
        census = read(paths[-1])
        if (census["colours"] != 4 or census["level"] != 23 or
                any(census["input_sha256"][k] != pins[k] for k in (names[0], *names[3:7]))):
            raise ValueError("The four-colour rotation census has different inputs")
        for row in census["additional_diagrams"]:
            if row["cartan_injective"]:
                shape = tuple(row["diagram"])
                if shape in protected or polarized(shape) != (row["negative"], row["positive"]):
                    raise ArithmeticError("An additional Cartan summand overlaps or has a different index")
                protected[shape] = polarized(shape)
        if one_dot_products:
            file = data/"su4-level23-one-dot.json"
            products = read(file)
            pins[file.name] = digest(file)
            if (products["products"] != products["cohomology"] or products["ordinary_charges"] != 132
                    or products["input_sha256"][paths[-1].name] != pins[paths[-1].name]
                    or any(digest(data/k) != h for k,h in products["input_sha256"].items())):
                raise ValueError("The balanced four-colour product certificate differs")
            for row in products["additional_cartan_diagrams"]:
                shape = tuple(row["diagram"])
                if (shape in protected or sum(shape) != 11 or shape[0] != 4
                        or polarized(shape) != (row["negative"],row["positive"])):
                    raise ArithmeticError("The product diagram or its signed character differs")
                protected[shape] = polarized(shape)
        zero_pages = {int(j): {int(r) for r,count in col.items() if count == 0}
                      for j,col in ten["remaining_charge_arrows"].items()}
    else:
        eleven = read(paths[-1])
        if eleven["input_sha256"][names[6]] != pins[names[6]] or eleven["diagrams"] != 56:
            raise ValueError("The complete three-colour degree-eleven target space differs")
        products_path = data/"su3-one-dot-product-diagrams.json"
        exact_path = data/"su3-level25-cohomology.json"
        ward_path = data/"su3-narrow-ward.json"
        products, exact, ward = map(read, (products_path, exact_path, ward_path))
        pins.update({p.name: digest(p) for p in (products_path, exact_path, ward_path)})
        if (exact["input_sha256"][products_path.name] != pins[products_path.name]
                or products["input_sha256"][names[5]] != pins[names[5]]
                or ward["input_sha256"][names[5]] != pins[names[5]]
                or ward["narrow_thirteen_permanent"] != ward["degrees"]["13"]["closed"]
                or exact["exact_four_column_nonhook"] != [
                    dict(diagram=row["diagram"], by_length=row["lengths"])
                    for row in products["wide_proper_product_lower"]]):
            raise ValueError("The full one-dot product spaces or degree-thirteen Ward data differ")
        for row in exact["exact_four_column_nonhook"]:
            shape = tuple(row["diagram"])
            h = row["by_length"]
            if shape in protected or len(h) != 13:
                raise ArithmeticError("A four-column product space overlaps another diagram")
            protected[shape] = sum(h[1::2]), sum(h[::2])
        # All narrow degree-thirteen classes have completions and the Ward result
        # excludes every incoming order throughout this window.
        for shape in partitions(13):
            if shape[0] <= 3:
                protected[shape] = polarized(shape)
        for row in narrow["kernel"]:
            shape = tuple(row["diagram"])
            if shape in partial or row["copies"] != 1 or row["length"] != 9:
                raise ArithmeticError("The degree-twelve Cartan kernel changed")
            negative, positive = polarized(shape)
            partial[shape] = negative-1, positive
        zero_pages = {j: {int(r) for r,end in eleven["vanishing_through_level"].items() if j <= end}
                      for j in range(CUTOFFS[n]+1)}
    # At the two largest Taylor degrees there are at most two dotted slots.
    # The only possible incoming map starts at a derivative-free source.
    shifts = list(weyl_shifts())
    for q in (CUTOFFS[n]//2-1, CUTOFFS[n]//2):
        if CUTOFFS[n]-2*q > 2 or any(
                r["classical"] != r["gravitons"] + r["threshold"] for r in bmn["by_level"].values()):
            raise ArithmeticError("The two-dot argument lacks complete derivative-free sources")
        for shape in partitions(q):
            if shape[0] > 3:
                continue
            theta = transpose(shape)
            w = (0, 0) + theta + (0,)*(3-len(theta))
            pair = [0, 0]
            for shift, coefficient in shifts:
                u = tuple(i+k for i,k in zip(w,shift,strict=True))
                if u in full:
                    index = parity_index(full[u],q)
                    for i in range(2):
                        pair[i] += coefficient*index[i]
            if shape in protected and protected[shape] != tuple(pair):
                raise ArithmeticError("The derivative-free and polarized indices differ")
            protected[shape] = tuple(pair)
    for shape, pair in protected.items():
        if min(pair) < 0 or sum(shape) <= 12 and polarized(shape) != pair:
            raise ArithmeticError(("The independent polarized cochain index differs", shape))
    if any(min(pair) < 0 or s in protected for s,pair in partial.items()):
        raise ArithmeticError("Invalid proper subspace of the permanent character")
    return protected, partial, zero_pages, pins


def calculate(repository, data, n, one_dot_products=False, first_order=None):
    cutoff = CUTOFFS[n]
    if one_dot_products and n != 4:
        raise ValueError("The additional product packet is at four colours")
    full = characters(data/f"su{n}-cochains.csv.gz", cutoff//2)
    protected, partial, zero_pages, pins = permanent_diagrams(repository, data, n, full, one_dot_products)
    permanent = {**protected, **partial}
    if full.keys() != {r[2:7] for r in blocks(n, cutoff) if r[-2:] == (0, 1)}:
        raise ValueError("An ordinary charge is missing from the frozen inventory")
    ordinary = {}
    for w, column in full.items():
        pair = parity_index(column, sum(w))
        ordinary[w] = {p: sign(sum(w))*p*i for p,i in zip((-1,1), pair, strict=True)}

    shifts = list(weyl_shifts())
    highest, saved = {}, {}
    closed_sources, closed_targets = set(), set()
    shapes = {q: [s for s in partitions(q) if len(s) < 3 or s[2] <= 3]
              for q in range(11, cutoff//2+1)}
    for w in sorted(ordinary):
        if dominant(w) != w:
            continue
        q = sum(w)
        chi = Counter({-1: 0, 1: 0})
        for shift, coefficient in shifts:
            u = tuple(x+y for x,y in zip(w,shift,strict=True))
            for p,value in ordinary.get(u, {}).items():
                chi[p] += coefficient*value
        highest[w] = chi
        # At these degrees every target is Cartan-injective and all outgoing maps vanish.
        if q <= (11 if n == 3 else 10):
            saved[w] = {p: p*sign(q)*v for p,v in chi.items()}
            closed_targets.add(w)
            closed_sources.add(w)
        else:
            types = rotation_character(w, shapes[q])
            saved[w] = {p: sum(k*permanent[s][i] for s,k in types.items() if s in permanent)
                        for i,p in enumerate((-1,1))}
            if all(s in protected for s in types):
                closed_targets.add(w)
            if all(s in protected or s[0] <= 3 for s in types):
                closed_sources.add(w)
        if min(saved[w].values()) < 0:
            raise ArithmeticError(("Negative permanent multiplicity", w))
    # Invert the Weyl differences with interlacing patterns on every ordinary weight.
    inverse = restrict_character(highest)
    if any(any(inverse[w][p] != v for p,v in chi.items()) for w,chi in ordinary.items()):
        raise ArithmeticError("The rotation characters do not reconstruct the signed finite cochains")

    graph = {w: set() for w in highest}
    edges = []
    screened = {}
    if first_order is not None:
        record = read(first_order)
        base = data/("su4-one-dot-page-indices.json" if one_dot_products else f"su{n}-rotation-page-indices.json")
        if (record["colours"] != n or record["cutoff"] != cutoff
                or record["input_sha256"].get(base.name) != digest(base) or first_order.name in pins):
            raise ValueError("The first-order certificate uses a different page or colour window")
        screened = {(tuple(a["source"]),tuple(a["target"])):a["rank_upper"] for a in record["arrows"]}
        original = {(tuple(u),tuple(v)) for u,v in read(base)["possible_arrows"] if v[0]-u[0]==1}
        if len(screened) != len(record["arrows"]) or screened.keys() != original or min(screened.values())<0:
            raise ValueError("The first-order rank bounds do not cover the original arrows")
        pins.update({first_order.name:digest(first_order),base.name:digest(base)})
    for w in highest:
        if w in closed_sources or w[:2] == (0, 0):
            continue
        j = 2*sum(w)+sum(w[:2])
        for r in range(1, min(w[2:])+1):
            t = (w[0]+r, w[1]+r, *(i-r for i in w[2:]))
            if t not in highest or 2*sum(t)+sum(t[:2]) != j:
                raise ArithmeticError("An admissible order leaves its physical rotation chain")
            if r not in zero_pages.get(j, set()) and t not in closed_targets:
                if first_order is not None and r==1 and screened[w,t]==0:
                    continue
                graph[w].add(t)
                graph[t].add(w)
                edges.append((w,t))

    levels, interacting, seen = {}, [], set()
    for w in highest:
        if w in seen:
            continue
        component, todo = set(), [w]
        while todo:
            v = todo.pop()
            if v not in component:
                component.add(v)
                todo.extend(graph[v] - component)
        seen.update(component)
        a,b,i,k,l = w
        dim = (a-b+1)*(i-k+1)*(i-l+2)*(k-l+1)//2
        if any((v[0]-v[1]+1)*sum(flavour_character(v[2:]).values()) != dim for v in component):
            raise ArithmeticError("An order connects inequivalent physical representations")
        j = 2*sum(w)+a+b
        block = levels.setdefault(j, Counter())
        record = {}
        for p in (-1, 1):
            chi = sum(highest[v][p] for v in component)
            even = sum(saved[v][p] for v in component if p*sign(sum(v)) == 1)
            odd = sum(saved[v][p] for v in component if p*sign(sum(v)) == -1)
            bound = even+odd+abs(chi-even+odd)
            # The independent minimum obeys b_even-b_odd=chi and both saved lower bounds.
            if bound != max(chi+2*odd, 2*even-chi):
                raise ArithmeticError("The surviving even and odd dimensions are inconsistent")
            block.update(index_lower=dim*abs(chi), protected=dim*(even+odd),
                         permanent_lower=dim*bound)
            record[str(p)] = dict(euler=chi, protected_even=even, protected_odd=odd, lower=bound)
        block.update(components=1, rotation_sectors=len(component), coupled_components=int(len(component)>1))
        if len(component) > 1:
            interacting.append(dict(level=j, rotation_dimension=dim, weights=sorted(component), parities=record))
    checked = read(data/f"su{n}-degree10-census.json")
    if (levels[21]["permanent_lower"] != checked["level21"]["permanent"]
            or levels[22]["permanent_lower"] != checked["level22"]["permanent"]):
        raise ArithmeticError("The Euler construction misses the complete low-level census")
    return dict(colours=n, cutoff=cutoff, input_sha256=pins, cartan_theorem_sha256=THEOREM_SHA256,
                rotation_sectors=len(highest), ordinary_charges=len(ordinary),
                levels=dict(sorted(levels.items())), possible_arrows=edges,
                coupled_components=interacting, window_lower=sum(r["permanent_lower"] for r in levels.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours", type=int, choices=(3,4), required=True)
    parser.add_argument("--one-dot-products", action="store_true")
    parser.add_argument("--first-order",type=Path,help="Remove Taylor channels proved to have zero first differential")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    args = parser.parse_args()
    result = calculate(args.repository.resolve(), args.data, args.colours, args.one_dot_products, args.first_order)
    raw = (json.dumps(result, separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes() != raw:
        raise ArithmeticError("The full-window rotation indices differ")
    print(result["colours"], result["window_lower"], len(result["possible_arrows"]))
