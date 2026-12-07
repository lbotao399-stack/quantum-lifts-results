"""Count whole ordinary charges whose classical and final dimensions are certified."""
import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

from bmn_sources import SOURCE_BLOBS, highest_columns
from cochain_dimensions import colour_traces
from degree_eleven_rotations import rotation_character
from degree_ten_census import digest, read
from review_rotation_page_indices import highest_columns as decompose, native_cochains, weights
from schur_characters import branching, partitions, transpose


def known_lengths(data, n, source, census, extension=None):
    first = {3:12, 4:11}[n]
    lengths = {}
    pins = {}

    def load(name):
        p = data/name
        pins[name] = digest(p)
        return read(p)

    def put(shape, h):
        h = tuple(h)
        if (len(h) != sum(shape)+1 or min(h)<0 or (shape in lengths and lengths[shape] != h)):
            raise ArithmeticError(("Inconsistent classical length multiplicities",shape))
        lengths[shape] = h

    for theta, rows in highest_columns(source,n).items():
        q = sum(theta)
        if q >= first:
            h = [0]*(q+1)
            for spin, row in enumerate(rows):
                h[q-spin] = row[4]
            put(transpose(tuple(x for x in theta if x)),h)
    for suffix,field in (("taylor-hooks","hooks"),("full-window-hooks","new_diagrams")):
        for record in load(f"su{n}-{suffix}.json")[field]:
            q, width = record["degree"],record["first_row"]
            if q < first:
                continue
            h = [0]*(q+1)
            for row in record["sectors"]:
                h[row[0]] += row[-2]
            put((width,)+(1,)*(q-width),h)
    packet = read(census)
    pins[census.name] = digest(census)
    if (packet["colours"] != n or packet["level"] != {3:26,4:23}[n]
            or packet["input_sha256"][f"su{n}-cochains.csv.gz"] != digest(data/f"su{n}-cochains.csv.gz")):
        raise ValueError("The adjacent-map packet has a different finite cochain input")
    if n == 3:
        earlier = load("su3-degree12-exact-charges.json")
        if packet["input_sha256"]["su3-degree12-exact-charges.json"] != pins["su3-degree12-exact-charges.json"]:
            raise ValueError("The earlier length basis differs")
        for row in earlier["known_diagrams"] + packet["additional_diagrams"]:
            put(tuple(row["diagram"]),row["by_length"])
    else:
        for r in packet["rotation_bounds"]:
            types = {tuple(b["shape"]): b["multiplicity"] for b in r["diagrams"]}
            new = types.keys() - lengths.keys()
            if len(new)>1 or not types:
                raise ValueError("A rotation does not isolate its unmeasured diagram")
            residual = [v-sum(m*lengths[s][y] for s,m in types.items() if s in lengths)
                        for y,v in enumerate(r["by_length"])]
            if new:
                s, = new
                if any(k%types[s] for k in residual):
                    raise ArithmeticError("A Taylor multiplicity is not integral")
                put(s,[k//types[s] for k in residual])
            elif any(residual):
                raise ArithmeticError("A second measurement gives different multiplicities")
        pure = load("su4-pure-all-lengths.json")
        put(tuple(pure["diagram"]),[0]+[r["dimension"]-r["incoming"]-r["outgoing"] for r in pure["by_length"]])
    if extension is not None:
        extra = read(extension)
        receipt = extension.with_stem(extension.stem+"-review")
        edge_names = {row["edge"] for row in extra["diagrams"]}
        expected = {**pins, **{k:digest(data/k) for k in edge_names if Path(k).name == k}}
        if (extra["colours"] != n or extra["derivative_free_blob"] != SOURCE_BLOBS[n]
                or len(edge_names) != len(extra["diagrams"]) or not edge_names <= expected.keys()
                or extra["input_sha256"] != expected or read(receipt)["packet_sha256"] != digest(extension)):
            raise ValueError("The additional rotation ranks lack a matching independent check")
        for row in extra["diagrams"]:
            shape = tuple(row["diagram"])
            if shape in lengths:
                raise ValueError("A polarized diagram has already been classified")
            put(shape,row["by_length"])
        pins.update({p.name:digest(p) for p in (extension,receipt)})
    return lengths,pins


def calculate(repository, data, n, source, census, index_path=None, extension=None, cartan=None):
    cutoff = {3:30, 4:28}[n]
    first = {3:12, 4:11}[n]
    lengths,pins = known_lengths(data,n,source,census,extension)
    native = data/f"su{n}-cochains.csv.gz"
    proof = index_path or data/f"su{n}-rotation-page-indices.json"
    indices = read(proof)
    pins.update({p.name:digest(p) for p in (native, proof)})
    if (indices["input_sha256"][native.name] != pins[native.name]
            or (indices["colours"],indices["cutoff"]) != (n,cutoff)):
        raise ValueError("The page calculation has different finite cochains")
    ordinary = native_cochains(native,n,cutoff)
    irreps = decompose(ordinary)
    shapes = {q:[s for s in partitions(q) if len(s)<3 or s[2]<=3] for q in range(first,cutoff//2+1)}
    colour_traces(repository)
    exact, support = {}, {}
    for w, row in irreps.items():
        q = sum(w)
        signed = [sum(p*(-1)**y*h for (y,c),h in row.items() if c==p) for p in (-1,1)]
        if q < first:
            if min(signed)<0:
                raise ArithmeticError("The low-degree Cartan character has a negative multiplicity")
            exact[w] = sum(signed)
            continue
        types = rotation_character(w,shapes[q])
        if not types.keys() <= lengths.keys():
            continue
        h = [sum(k*lengths[s][y] for s,k in types.items()) for y in range(q+1)]
        exact[w] = sum(h)
        # When the signed bounds saturate, all classes at length y have C=(-1)^y.
        if [sum(h[1::2]),sum(h[::2])] == signed:
            support[w] = {(y,(-1)**y) for y,k in enumerate(h) if k}
        else:
            support[w] = {(y,p) for y,p in row if h[y] and row[y,p]}
        if any(k > row[y,-1]+row[y,1] for y,k in enumerate(h)) or sum(map(abs,signed)) > sum(h):
            raise ArithmeticError(("Length dimensions violate the native cochain bounds",w))
    possible, excluded = [], []
    for a,b in indices["possible_arrows"]:
        a,b = tuple(a),tuple(b)
        r = b[0]-a[0]
        left = support.get(a,irreps[a])
        right = support.get(b,irreps[b])
        pairs = [(y,p) for y,p in left if (y+1-r,p) in right]
        (possible if pairs else excluded).append((a,b))
    cartan_zero = set()
    if cartan is not None:
        certificate = read(cartan)
        review_path = cartan.with_stem(cartan.stem + "-review")
        review = read(review_path)
        pins.update({p.name:digest(p) for p in (cartan, review_path)})
        cartan_zero = {(tuple(row["source"]), tuple(row["target"])) for row in certificate["excluded_arrows"]}
        if ((certificate["colours"], certificate["cutoff"]) != (n, cutoff)
                or certificate["input_sha256"].get(proof.name) != pins[proof.name]
                or review["packet_sha256"] != pins[cartan.name]
                or review["excluded_arrows"] != len(cartan_zero)
                or not cartan_zero <= set(possible + excluded)):
            raise ValueError("Cartan exclusion belongs to a different differential inventory")
    incident = {w for edge in possible if edge not in cartan_zero for w in edge}
    # Positive-character expansion marks every ordinary weight which receives
    # even one unresolved highest-weight space, including multiplicities.
    unknown_classical, unknown_final = set(), set()
    classical = Counter()
    for w in irreps:
        char = weights(w)
        if w in exact:
            classical.update({v:m*exact[w] for v,m in char.items()})
        else:
            unknown_classical.update(char)
        if w not in exact or w in incident:
            unknown_final.update(char)

    levels, rows = defaultdict(Counter), []
    for w, finite in sorted(ordinary.items()):
        j,q = 2*sum(w)+sum(w[:2]),sum(w)
        b = levels[j]
        b["charges"] += 1
        if q >= first:
            types = branching(w)
            if (types.keys() <= lengths.keys()) != (w not in unknown_classical):
                raise ArithmeticError(("The ordinary and rotation completeness tests differ",w))
            if w not in unknown_classical and sum(m*sum(lengths[s]) for s,m in types.items()) != classical[w]:
                raise ArithmeticError(("The ordinary and rotation dimensions differ",w))
        if w in unknown_classical:
            continue
        h = classical[w]
        if sum(abs(sum((-1)**y*k for (y,c),k in finite.items() if c==p)) for p in (-1,1)) > h:
            raise ArithmeticError("The ordinary signed cochain bound exceeds the exact dimension")
        permanent = w not in unknown_final
        rows.append([w,h,permanent])
        b.update(exact_classical_charges=1, exact_classical_dimension=h,
                 exact_final_charges=int(permanent),exact_final_dimension=h if permanent else 0)
    for j in range(0, min(23,cutoff)+1):
        if j in levels and j<=({3:25,4:22}[n]):
            b=levels[j]
            if b["exact_final_charges"] != b["charges"] or b["exact_final_dimension"] != indices["levels"][str(j)]["permanent_lower"]:
                raise ArithmeticError(("A previously settled level failed its exact control",j))
    totals = Counter()
    for v in levels.values():
        totals.update(v)
    result = dict(colours=n, cutoff=cutoff, input_sha256=pins, derivative_free_blob=SOURCE_BLOBS[n],
                  diagrams_by_degree={q:sum(sum(s)==q for s in lengths) for q in shapes},
                  levels=dict(sorted(levels.items())), totals=totals,
                  arrows_excluded_by_length_and_conjugation=excluded, exact_ordinary_charges=rows)
    if cartan is not None:
        result["cartan_exclusions"] = dict(certificate=cartan.name, arrows=sorted(cartan_zero))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--colours",type=int,choices=(3,4),required=True)
    parser.add_argument("--source",type=Path,required=True)
    parser.add_argument("--census",type=Path,required=True)
    parser.add_argument("--indices",type=Path)
    parser.add_argument("--extension",type=Path,help="Independently checked additional Taylor rotations")
    parser.add_argument("--cartan",type=Path,help="Reviewed Cartan exclusions on the same rotation inventory")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    args=parser.parse_args()
    result=calculate(args.repository.resolve(),args.data,args.colours,args.source,args.census,args.indices,
                     args.extension,args.cartan)
    raw=(json.dumps(result,separators=(",",":"))+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("Whole-charge coverage differs")
    print(result["totals"],len(result["arrows_excluded_by_length_and_conjugation"]))
