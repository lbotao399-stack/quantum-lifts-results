"""Check complete ordinary charges by signed permutation cycles and native Euler characters."""
import argparse
from collections import Counter, defaultdict
import json
from math import factorial
from pathlib import Path

from flint import fmpz_mat

from bmn_sources import SOURCE_BLOBS, highest_columns
from bmn_taylor_descendants import weyl_shifts
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from frontier import CUTOFFS, blocks
from orbit_level import dominant
from review_cochain_dimensions import permutations_by_type
from review_rotation_page_indices import native_cochains
from review_schur_census import cycle_coefficients
from schur_characters import transpose


def cycle_characters(degree, weights, character):
    classes = permutations_by_type(degree)
    shapes = [s for s in classes if len(s) <= 2 or s[2] <= 3]
    chars = fmpz_mat([[character(s, rho)*size for rho, size in classes.items()] for s in shapes])
    traces = fmpz_mat([[cycle_coefficients(rho).get(w, 0) for w in weights] for rho in classes])
    coefficients = chars * traces
    order = factorial(degree)
    out = {}
    for j, w in enumerate(weights):
        entries = {}
        for i, shape in enumerate(shapes):
            m, rem = divmod(int(coefficients[i,j]), order)
            if m < 0 or rem:
                raise ArithmeticError("Invalid multiplicity in a signed cycle character")
            if m:
                entries[shape] = m
        out[w] = entries
    cycle_coefficients.cache_clear()
    return out


def contains(highest, w):
    # GL(2) and GL(3) dominance at fixed central weights.
    return (sum(highest[:2]) == sum(w[:2]) and sum(highest[2:]) == sum(w[2:])
            and highest[1] <= min(w[:2]) and max(w[:2]) <= highest[0]
            and highest[4] <= min(w[2:]) and max(w[2:]) <= highest[2])


def review(repository, data, source, census, packet, extension=None, cartan=None):
    result = read(packet)
    n = result["colours"]
    cutoff, first = CUTOFFS[n], {3:12, 4:11}[n]
    if result["cutoff"] != cutoff or result["derivative_free_blob"] != SOURCE_BLOBS[n]:
        raise ValueError("The rank, cutoff or derivative-free source differs")
    for name, expected in result["input_sha256"].items():
        if Path(name).name != name or digest(census if name == census.name else data/name) != expected:
            raise ValueError(("Unpinned input", name))
    if census.name not in result["input_sha256"]:
        raise ValueError("The adjacent-rank census is missing")
    ordinary = native_cochains(data/f"su{n}-cochains.csv.gz", n, cutoff)
    if set(ordinary) != {r[2:7] for r in blocks(n,cutoff) if r[-2:] == (0,1)}:
        raise ValueError("The native charge manifest is incomplete")
    signed = {w:sum(p*(-1)**y*h for (y,p), h in row.items()) for w,row in ordinary.items()}

    known, corrections = set(), {}
    for theta, rows in highest_columns(source, n).items():
        if sum(theta) < first:
            continue
        shape = transpose(theta)
        known.add(shape)
        w = (0,0) + theta
        index = sum(sign*signed.get(tuple(i+j for i,j in zip(w,shift)),0)
                    for shift,sign in weyl_shifts())
        excess = sum(row[4] for row in rows) - index
        if excess < 0 or excess % 2:
            raise ArithmeticError("Invalid derivative-free Euler excess")
        if excess:
            corrections[shape] = excess
    for stem, field in (("taylor-hooks", "hooks"), ("full-window-hooks", "new_diagrams")):
        for r in read(data / f"su{n}-{stem}.json")[field]:
            if r["degree"] >= first:
                known.add((r["first_row"],) + (1,)*(r["degree"]-r["first_row"]))
    measured = read(census)
    known.update(tuple(r["diagram"]) for r in measured["additional_diagrams"])
    if n == 3:
        known.update(tuple(r["diagram"]) for r in read(data/"su3-degree12-exact-charges.json")["known_diagrams"])
    else:
        known.add(tuple(read(data/"su4-pure-all-lengths.json")["diagram"]))
    if extension is not None:
        proof=extension.with_stem(extension.stem+"-review")
        extra=read(proof)
        if (result["input_sha256"].get(extension.name)!=digest(extension)
                or result["input_sha256"].get(proof.name)!=digest(proof)
                or extra["packet_sha256"]!=digest(extension) or extra["colours"]!=n):
            raise ValueError("Missing the independently checked rotation extension")
        for row in extra["rotations"]:
            shape=tuple(row["diagram"])
            if shape in known:
                raise ValueError("A measured diagram occurs twice")
            known.add(shape)
    counts = Counter(map(sum, known))
    if {int(q):k for q,k in result["diagrams_by_degree"].items()} != counts:
        raise ArithmeticError("The list of known Taylor diagrams differs")

    index_names = [k for k in result["input_sha256"] if k.endswith("-page-indices.json")]
    if len(index_names) != 1:
        raise ValueError("Expected one pinned formal differential inventory")
    indices = read(data/index_names[0])
    excluded = {(tuple(a),tuple(b)) for a,b in result["arrows_excluded_by_length_and_conjugation"]}
    if excluded:
        from exact_window_charges import known_lengths
        from review_first_order_taylor_channels import rotation
        from review_rotation_page_indices import highest_columns as rotation_columns
        colour_traces(repository)
        lengths,_ = known_lengths(data,n,source,census,extension)
        highest = rotation_columns(ordinary)
        support = {}
        for w in {tuple(v) for edge in indices["possible_arrows"] for v in edge}:
            finite = highest[w]
            support[w] = {(y,c) for (y,c),k in finite.items() if k}
            pieces = rotation(w)
            if sum(w)<first or not pieces.keys()<=lengths.keys():
                continue
            h = [sum(k*lengths[s][y] for s,k in pieces.items()) for y in range(sum(w)+1)]
            defect = sum(h) - sum(c*(-1)**y*k for (y,c),k in finite.items())
            if defect<0:
                raise ArithmeticError("An Euler lower bound exceeds the measured character")
            support[w] = {(y,c) for y,c in support[w] if h[y] and (defect or c==(-1)**y)}
        zeros = set()
        for left,right in indices["possible_arrows"]:
            a,b = tuple(left),tuple(right)
            shift = 1-(b[0]-a[0])
            if not any((y-shift,c) in support[a] for y,c in support[b]):
                zeros.add((a,b))
        if excluded != zeros:
            raise ArithmeticError("Length and conjugation supports give different arrows")
    if ("cartan_exclusions" in result) != (cartan is not None):
        raise ValueError("Supply the Cartan exclusion certificate declared by the charge table")
    if cartan is not None:
        cert = read(cartan)
        check_path = cartan.with_stem(cartan.stem+"-review")
        checked = read(check_path)
        if (cert["colours"]!=n or cert["cutoff"]!=cutoff
                or cert["input_sha256"].get(index_names[0])!=digest(data/index_names[0])
                or result["input_sha256"].get(cartan.name)!=digest(cartan)
                or result["input_sha256"].get(check_path.name)!=digest(check_path)
                or checked["packet_sha256"]!=digest(cartan)
                or checked["excluded_arrows"]!=len(cert["excluded_arrows"])):
            raise ValueError("The Cartan rank proof has different endpoints or inputs")
        pairs = [[row["source"],row["target"]] for row in cert["excluded_arrows"]]
        allowed = {tuple(map(tuple,pair)) for pair in indices["possible_arrows"]}
        if (result["cartan_exclusions"] != {"certificate":cartan.name,"arrows":sorted(pairs)}
                or len({tuple(map(tuple,pair)) for pair in pairs}) != len(pairs)
                or any(tuple(map(tuple,pair)) not in allowed for pair in pairs)):
            raise ValueError("The recorded Cartan exclusions differ from the reviewed native arrows")
        for row in cert["excluded_arrows"]:
            if not (row["source_closed"] or row["target_injective"]):
                raise ArithmeticError("Missing reason for the zero map")
            excluded.add((tuple(row["source"]),tuple(row["target"])))
    endpoints = defaultdict(set)
    for pair in indices["possible_arrows"]:
        if tuple(map(tuple,pair)) in excluded:
            continue
        for v in pair:
            endpoints[sum(v),sum(v[:2])].add(tuple(v))
    colour_traces(repository)
    from exact_dims import character
    chars = {}
    for q in range(first, cutoff//2 + 1):
        weights = sorted({dominant(w) for w in ordinary if sum(w) == q})
        chars.update(cycle_characters(q, weights, character))
    rows, levels, exceptional = [], defaultdict(Counter), []
    for w in sorted(ordinary):
        q, dots = sum(w), sum(w[:2])
        b = levels[2*q+dots]
        b["charges"] += 1
        mult = chars.get(dominant(w), {})
        if mult.keys() - known:
            continue
        extra = sum(mult.get(s,0)*size for s,size in corrections.items())
        h = signed[w] + extra
        if h < 0:
            raise ArithmeticError("A certified ordinary dimension is negative")
        if extra:
            exceptional.append(dict(weight=w, signed=signed[w], dimension=h))
        final = not any(contains(v,w) for v in endpoints[q,dots])
        rows.append([list(w), h, final])
        b.update(exact_classical_charges=1, exact_classical_dimension=h,
                 exact_final_charges=int(final), exact_final_dimension=h if final else 0)
    totals = sum(levels.values(), Counter())
    if (rows != result["exact_ordinary_charges"] or totals != result["totals"]
            or any(levels[j] != v for j,v in ((int(k),v) for k,v in result["levels"].items()))
            or len(levels) != len(result["levels"])):
        raise ArithmeticError("Signed cycles, ordinary Euler indices or final-page coverage disagree")
    return dict(colours=n, cutoff=cutoff, packet_sha256=digest(packet), native_rows=sum(
        len(row) for row in ordinary.values()), totals=totals,
        derivative_free_excess=[dict(diagram=s,excess=h) for s,h in corrections.items()],
        exceptional_ordinary_charges=exceptional)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository", type=Path, required=True)
    p.add_argument("--data", type=Path, default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--census", type=Path, required=True)
    p.add_argument("--packet", type=Path, required=True)
    p.add_argument("--extension",type=Path)
    p.add_argument("--cartan",type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out", type=Path)
    mode.add_argument("--verify", type=Path)
    a = p.parse_args()
    receipt = review(a.repository.resolve(), a.data, a.source, a.census, a.packet, a.extension, a.cartan)
    raw = (json.dumps(receipt, indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes() != raw:
        raise ArithmeticError("The independent whole-charge receipt differs")
    print(receipt["totals"], flush=True)
