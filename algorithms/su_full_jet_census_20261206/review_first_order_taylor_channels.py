"""Recover the first-order rank bounds from ordinary finite cochains and determinant weights."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

from bmn_taylor_descendants import weyl_shifts
from degree_ten_census import digest, read
from exact_window_charges import known_lengths
from narrow_taylor_ward import highest_weight
from review_rotation_page_indices import highest_columns, native_cochains, permanent_characters
from schur_characters import branching, partitions, transpose


@cache
def rotation(w):
    result = Counter()
    for shift, sign in weyl_shifts():
        u = tuple(i+j for i,j in zip(w,shift,strict=True))
        if min(u)>=0:
            result.update({s:sign*m for s,m in branching(u).items()})
    if min(result.values(),default=0)<0:
        raise ArithmeticError("A rotation multiplicity is negative")
    return +result


def finite_diagrams(cochains, degrees, cutoff):
    finite = {}
    for q in sorted(degrees):
        least = {}
        for s in partitions(q):
            if len(s)>2 and s[2]>3:
                continue
            col = transpose(s)+(0,0,0)
            rows = s+(0,0)
            w = (max(0,rows[0]-3),max(0,rows[1]-3),*col[:3])
            if 2*q+sum(w[:2])<=cutoff:
                least[s] = w
        for s,w in sorted(least.items(),key=lambda item:sum(item[1][:2])):
            m = rotation(w)
            if m[s] != 1 or m.keys()-finite.keys() != {s}:
                raise ArithmeticError("The first dotted rotation does not isolate its diagram")
            result = cochains[w].copy()
            for other,k in m.items():
                if other != s:
                    result.subtract({j:k*h for j,h in finite[other].items()})
            if min(result.values(),default=0)<0:
                raise ArithmeticError("A recovered diagram has a negative finite dimension")
            finite[s] = +result
    for w, row in cochains.items():
        if sum(w) not in degrees:
            continue
        recovered = Counter()
        for s,m in rotation(w).items():
            recovered.update({yp:m*d for yp,d in finite[s].items()})
        if recovered != row:
            raise ArithmeticError("The diagrams fail to reconstruct a finite rotation")
    return finite


def check(data, source, census, packet):
    cert = read(packet)
    n, cutoff, slots = cert["colours"], cert["cutoff"], cert["ward_input_slots"]
    pins = cert["input_sha256"]
    if pins.get(census.name) != digest(census) or any(Path(k).name != k or digest(data/k) != h for k,h in pins.items()):
        raise ValueError("A pinned first-order input differs")
    def get(name):
        if name not in pins:
            raise ValueError("Missing first-order input " + name)
        return read(data/name)

    identity = get(f"ward-separation-degree{slots}.json")
    receipt = get(f"ward-separation-degree{slots}-review.json")
    earlier = get("reverse-ward-nine.json")
    def input_degree(coefficient):
        return sum(a+b+len(t) for a,b,t in coefficient[1:-1])
    lower = [c for c in identity["coefficients"] if input_degree(c)<=earlier["degree"]]
    encoded = json.dumps(identity["coefficients"],separators=(",",":")).encode()
    if (lower != earlier["coefficients"] or sha256(encoded).hexdigest() != receipt["coefficient_sha256"]
            or [(v["colours"],v["colour_separation"]["adjoint_trace"]) for v in (identity,receipt)]
            != [(3,6),(4,8)] or any(v["colour_separation"]["four_leg_evaluations"] !=
                [[1,0,-1],[-1,-1,0]] for v in (identity,receipt))):
        raise ArithmeticError("The Ward solution, lower-degree control or colour tensors differ")
    base = get("su3-rotation-page-indices.json" if n==3 else "su4-one-dot-page-indices.json")
    ordinary = native_cochains(data/f"su{n}-cochains.csv.gz",n,cutoff)
    cochains = highest_columns(ordinary)
    full, partial = permanent_characters(n,cutoff,get,cochains,n==4)
    lengths, _ = known_lengths(data,n,source,census)
    expected = {(tuple(w),tuple(t)) for w,t in base["possible_arrows"] if t[0]-w[0]==1}
    if (len(cert["arrows"]) != len(expected) or
            {(tuple(r["source"]),tuple(r["target"])) for r in cert["arrows"]} != expected):
        raise ValueError("The tested first-order rotation pairs differ")
    degrees = {sum(w) for edge in expected for w in edge}
    finite = finite_diagrams(cochains,degrees,cutoff)
    shapes = {highest_weight(s):s for s in finite}
    if len(shapes)!=len(finite):
        raise ArithmeticError("Two diagrams have the same super highest weight")

    @cache
    def bounds(s):
        row = finite[s].copy()
        if s not in lengths:
            return row
        h = lengths[s]
        # At fixed length, wrong conjugation contributes twice to the Euler deficit.
        excess = sum(h)-sum((-1)**y*p*v for (y,p),v in row.items())
        if excess<0 or excess%2:
            raise ArithmeticError("The signed index exceeds the exact cohomology")
        return Counter({(y,p):min(h[y],v) for (y,p),v in row.items() if excess or p==(-1)**y})

    @cache
    def in_bounds(s):
        if s not in partial:
            return bounds(s)
        kernel = get(f"su{n}-degree12-restriction.json")["kernel"]
        result = Counter()
        for r in kernel:
            if tuple(r["diagram"]) == s:
                result[r["length"],(-1)**r["length"]] += r["copies"]
        return result

    totals = {}
    for r in cert["arrows"]:
        w,t = tuple(r["source"]),tuple(r["target"])
        outgoing = {s:m for s,m in rotation(w).items() if s not in full and s[0]>3}
        incoming = {s:m for s,m in rotation(t).items() if s not in full}
        pairs, bound = [], Counter()
        for s,m in outgoing.items():
            u,v,*odd = highest_weight(s)
            dest = shapes.get((u+1,v+1,*(k-1 for k in odd)))
            if dest not in incoming:
                continue
            if incoming[dest]!=m:
                raise ArithmeticError("The determinant twist changes a rotation multiplicity")
            pairs.append([list(s),list(dest),m])
            for (y,p),v in (bounds(s)&in_bounds(dest)).items():
                if sum(w)-y+2 <= slots:
                    bound[y,p] += m*v
        left, right = Counter(), Counter()
        for table,types,capacity in ((left,outgoing,bounds),(right,incoming,in_bounds)):
            for s,m in types.items():
                for (y,p),v in capacity(s).items():
                    if sum(w)-y+2 > slots:
                        table[y,p] += m*v
        bound += left & right
        rows = [[y,p,k] for (y,p),k in sorted(bound.items()) if k]
        j = 2*sum(t)+sum(t[:2])
        if (j != r["level"] or sum(bound.values()) != r["rank_upper"]
                or rows != r["possible_by_length_and_parity"] or sorted(pairs) != r["ward_partners"]):
            raise ArithmeticError(("The independent first-order rank bound differs",w,t))
        totals.setdefault(str(j),Counter()).update(tested=1,excluded=int(not rows),remaining=int(bool(rows)))
    if totals != cert["by_level"]:
        raise ArithmeticError("The level counts differ")
    return dict(colours=n,packet_sha256=digest(packet),native_cochain_rows=sum(map(len,ordinary.values())),
                finite_diagrams=len(finite),lower_degree_coefficients=len(lower),by_level=totals)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    for name in ("source","census","packet"):
        p.add_argument("--"+name,type=Path,required=True)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    result=check(a.data,a.source,a.census,a.packet)
    raw=(json.dumps(result,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The independently recovered Taylor channels differ")
    print(result["finite_diagrams"],result["by_level"],flush=True)
