"""Specialize the symplectic colour Cartan to the exceptional trace-zero plane."""
import argparse
from collections import Counter
from functools import cache
from itertools import permutations
import json
from math import comb
from pathlib import Path
from zipfile import ZipFile

from flint import nmod_mat

from cartan_kernel import coefficient_rows, pivots
from cartan_products import reflections
from compressed_images import setup
from first_spin_restriction import orbit_polynomial, symmetric
from product_quotient import recipes_at
from three_flavour_products import mask_product
from two_flavours import PRIME


def triples(n):
    for i in range(n+1):
        for j in range(n-i+1):
            yield i, j, n-i-j


def colour_orbits(a, b):
    for x in triples(a):
        for y in triples(b):
            pairs = tuple(zip(x, y))
            if pairs == tuple(sorted(pairs)) and all((i+j) % 2 == 0 for i,j in pairs):
                yield pairs


def coefficients(orbit, a, b):
    row = [0]*((a+1)*(b+1))
    for (i,j), _, (k,l) in sorted(set(permutations(orbit))):
        sign = (-1)**(k+l)
        for u in range(k+1):
            for v in range(l+1):
                row[(i+u)*(b+1)+j+v] += sign*comb(k,u)*comb(l,v)
    return row


@cache
def interpolation(degree):
    return nmod_mat([[pow(i,j,PRIME) for j in range(degree+1)]
                     for i in range(degree+1)], PRIME).inv()


def evaluated_coefficients(orbit, a, b):
    terms = sorted(set(permutations(orbit)))
    grid = []
    for u in range(a+1):
        x = (u,1,-u-1)
        row = []
        for v in range(b+1):
            y = (v,1,-v-1)
            row.append(sum(x[0]**i*y[0]**j*x[1]**k*y[1]**l*x[2]**m*y[2]**n
                           for (i,j),(k,l),(m,n) in terms) % PRIME)
        grid.append(row)
    matrix = interpolation(a)*nmod_mat(grid,PRIME)*interpolation(b).transpose()
    return [int(c) for c in matrix.entries()]


def tensor_checks():
    matrices = list(reflections("G2"))
    characters = [(int(g.trace()), int(g[0,0]*g[1,1]-g[0,1]*g[1,0])) for g in matrices]
    blocks = []
    for n in range(16):
        ranks = []
        for b in range(n//2+1):
            a = n-b
            orbits = list(colour_orbits(a,b))
            rows = [coefficients(orbit,a,b) for orbit in orbits]
            expected, remainder = divmod(sum(symmetric(t,d,a)*symmetric(t,d,b) for t,d in characters),
                                         len(characters))
            matrix = nmod_mat(rows, PRIME) if rows else nmod_mat(0,(a+1)*(b+1),PRIME)
            chosen = pivots(matrix.transpose().tolist(), PRIME) if rows else []
            if remainder or len(chosen) != expected:
                raise ArithmeticError(("The orbit restriction misses a Weyl invariant",a,b,len(chosen),expected))
            selected = [rows[i] for i in chosen]
            cols = pivots(selected, PRIME) if selected else []
            square = [[row[j] for j in cols] for row in selected]
            det = int(nmod_mat(square, PRIME).det()) if square else 1
            for i in chosen:
                if evaluated_coefficients(orbits[i],a,b) != [int(v) % PRIME for v in rows[i]]:
                    raise ArithmeticError(("Interpolated plane coefficients differ",a,b,i))
            if det == 0:
                raise ArithmeticError("The plane coefficient minor is singular")
            ranks.append(len(chosen))
            blocks.append(dict(degrees=[a,b],source_orbits=len(rows),rank=len(chosen),
                               source_rows=chosen,monomial_columns=cols,determinant=det))
        tensor_rank = sum((ranks[b]-(ranks[b-1] if b else 0)) *
                          (comb(n,b)-(comb(n,b-1) if b else 0)) for b in range(len(ranks)))
        if tensor_rank*len(characters) != sum(t**n for t,_ in characters):
            raise ArithmeticError(("The two-row Schur components miss an invariant tensor",n))
    return blocks


@cache
def specialize_monomial(mask, powers):
    """Substitute the third diagonal entry in each commuting and exterior letter."""
    if len(powers) != 12 or mask >> 9:
        raise ValueError("Unexpected symplectic Cartan monomial")
    terms = {(0, ()): 1}
    for i in range(4):
        x,y,z = powers[3*i:3*i+3]
        terms = {(m, (*p,x+k,y+z-k)): c*(-1)**z*comb(z,k)
                 for (m,p),c in terms.items() for k in range(z+1)}
    for i in range(9):
        if not mask & (1 << i):
            continue
        species, colour = divmod(i,3)
        choices = ((colour,1),) if colour < 2 else ((0,-1),(1,-1))
        after = Counter()
        for (m,p),c in terms.items():
            for target,sign in choices:
                bit = 1 << (2*species+target)
                after[m|bit,p] += c*sign*mask_product(m,bit)
        terms = {k:v for k,v in after.items() if v}
    return {(m,*p):c for (m,p),c in terms.items() if c}


def specialize_polynomial(row):
    actual = Counter()
    for (mask,*powers), c in row.items():
        for m,v in specialize_monomial(mask,tuple(powers)).items():
            actual[m] += c*v
    return {m:v for m,v in actual.items() if v}


def factors(repository):
    setup(repository)
    from sp_direct_hw_cartan_products_v1 import generators

    family = generators(251)
    singletons = [(i,) for i in range(len(family))]
    left = coefficient_rows("Sp3",family,singletons)
    right = coefficient_rows("G2",family,singletons)
    counts = Counter()
    for factor, native, wanted in zip(family,left,right,strict=True):
        if specialize_polynomial(native) != wanted:
            raise ArithmeticError(("Specializing a native closed trace differs",factor["name"]))
        counts[factor["name"][0]] += 1
    return dict(sorted(counts.items()))


def missing_highest_vectors(data):
    """Lift both exceptional cokernel representatives using even colour multiplicities."""
    exceptional = json.loads((data/"first-spin-G2-restriction.json").read_bytes())
    weight = (13,1,1)
    packet, = (p for p in exceptional["product_minors"] if tuple(p["weight"]) == weight)
    family, _ = recipes_at("G2",weight,1)
    rows = []
    for witness in packet["witnesses"]:
        row = Counter()
        for (c,_), part in zip(witness,coefficient_rows("G2",family,[r for _,r in witness]),strict=True):
            row.update({m:c*v for m,v in part.items()})
        rows.append(row)
    lifts = [Counter(),Counter()]
    for s in range(3):
        for r in range(3):
            for species in range(3):
                powers = [0]*12
                powers[s] = 12
                powers[3*species+r] += 1
                monomial = (1 << (3*species+r), *powers)
                if r != s:
                    lifts[0][monomial] += 2
                else:
                    lifts[1][monomial] -= 2
    for j,lift in enumerate(lifts):
        image = specialize_polynomial(lift)
        if image != {m:c for m,c in orbit_polynomial(j).items() if c}:
            raise ArithmeticError("The signed-permutation polynomial gives a different exceptional vector")
        rows.append(image)
    certificate = exceptional["cokernel_minor"]
    cols = list(map(tuple,certificate["columns"]))
    if len(rows) != len(cols) or len(cols) != 9 or certificate["prime"] != PRIME:
        raise ValueError("Incomplete exceptional cokernel minor")
    det = int(nmod_mat([[row.get(c,0) for c in cols] for row in rows],PRIME).det())
    if not det or det != certificate["determinant"]:
        raise ArithmeticError("The two lifted vectors fail the exceptional coefficient minor")
    return dict(weight=list(weight),source_monomials=[len(row) for row in lifts],
                target_monomials=[len(row) for row in rows[-2:]],product_rows=packet["rank"],
                extended_rank=len(cols),determinant=det)


def level_rows(data):
    def load(name):
        return json.loads((data/name).read_bytes())
    characters = [load("cartan-character-"+g+".json") for g in ("Sp3","G2")]
    exceptional = load("restriction-G2.json")
    first = load("first-spin-Sp3-image.json")
    products = [load(f"product-character-Sp3-{spin}.json") for spin in (3, 5)]
    seventh = load("restriction-Sp3-7.json")
    if any(r["level"] != 30 for r in [*characters,exceptional,first,*products,seventh]):
        raise ValueError("Unexpected BMN level")
    if ([r["group"] for r in characters] != ["Sp3","G2"] or exceptional["group"] != "G2"
            or (first["group"],first["spin"],seventh["group"],seventh["spin"]) != ("Sp3",1,"Sp3",7)):
        raise ValueError("Wrong source, target or spin")
    from symplectic_product_character import assemble
    for spin, character in zip((3, 5), products, strict=True):
        if assemble(spin, character["blocks"]) != character:
            raise ArithmeticError(f"Inconsistent spin-{spin} product character")
    with ZipFile(data/"balanced.zip") as z:
        top = json.loads(z.read("Sp3/top-review.json"))
    if top["group"] != "Sp3" or top["number_of_flavour_columns"] != 27:
        raise ValueError("Incomplete symplectic upper-spin census")
    known = {r["spin"]:0 for r in top["rows"] if r["complete"] and r["cohomology_upper"] == 0}
    known.update({1:first["rank"], 7:seventh["rank"]})
    known.update({r["spin"]:r["dimension"] for r in products})
    result = []
    for left,right,native in zip(*(c["rows"] for c in characters),exceptional["rows"],strict=True):
        s = left["spin"]
        if s != right["spin"] or s != native["spin"] or right["dimension"] != native["target"]:
            raise ArithmeticError("The native and Cartan rows do not agree")
        if not left["dimension"] and not right["dimension"]:
            continue
        l,r,p = left["dimension"],right["dimension"],native["rank"]
        row = dict(spin=s,symplectic=l,exceptional=r,plane_kernel=l-r,
                   product_image_on_plane=p,exceptional_product_cokernel=r-p)
        if s in known:
            source = known[s]
            row.update(symplectic_product_image=source,product_kernel=source-p,
                       cokernel_map_kernel=(l-source)-(r-p))
            if row["product_kernel"] < 0 or row["cokernel_map_kernel"] < 0:
                raise ArithmeticError("The specialization exceeds a certified dimension")
        result.append(row)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    out = p.add_mutually_exclusive_group(required=True)
    out.add_argument("--out",type=Path)
    out.add_argument("--verify",type=Path)
    a = p.parse_args()
    result = dict(prime=PRIME,bidegrees=tensor_checks(),universal_factors=factors(a.repository.resolve()),
                  cokernel_lifts=missing_highest_vectors(a.data),level30=level_rows(a.data))
    blob = (json.dumps(result,separators=(",",":"))+"\n").encode()
    if a.verify:
        if a.verify.read_bytes() != blob:
            raise ArithmeticError("The Cartan plane certificate differs")
    else:
        a.out.write_bytes(blob)
    print(len(result["bidegrees"]),result["universal_factors"],result["level30"])
