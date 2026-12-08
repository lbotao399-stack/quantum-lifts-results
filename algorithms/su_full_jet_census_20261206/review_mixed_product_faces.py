"""Rebuild every selected product minor in sorted Cartan monomials at two primes."""
import argparse
from itertools import combinations
import json
from pathlib import Path

from flint import nmod_mat
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from low_levels import native
from polarized_cochains import polarized_column
from review_cartan_dressings import CoordinateCheck
from review_exact_window_charges import cycle_characters
from cochains import as_word, multiply


def factor_table(su, chart, rows):
    result = []
    for record in rows:
        w, length = tuple(record["weight"]), record["length"]
        terms = [(as_word(word), c) for word,c in record["terms"]]
        if (not any(w) or not terms or len(dict(terms)) != len(terms)
                or any(type(c) != int or not c for _,c in terms)):
            raise ValueError("Invalid positive-degree trace representative")
        for word, _ in terms:
            if len(word)!=1 or len(word[0])!=length:
                raise ValueError("The stated single-trace length differs")
            degrees = [(a,b,*(int(i in t) for i in range(3))) for a,b,t in word[0]]
            if tuple(map(sum,zip(*degrees,strict=True)))!=w:
                raise ValueError("A term has the wrong Taylor degree")
        if any(su.differential(dict(terms)).values()):
            raise ArithmeticError("A proposed factor has nonzero native differential")
        result.append((w, length, chart.polynomial(terms)))
    return result


def check_weight(su, n, face):
    w = tuple(face["weight"])
    flavours = [i for i,degree in enumerate(w[2:]) if degree]
    letters = [(a,b,t) for a in range(w[0]+1) for b in range(w[1]+1)
               for size in range(len(flavours)+1) for t in combinations(flavours,size) if a or b or t]
    chart = CoordinateCheck(None,n,w,letters)
    try:
        factors = factor_table(su,chart,face["factors"])
        by_length = {}
        for block in face["lengths"]:
            y = block["length"]
            if y in by_length:
                raise ValueError("A length was counted twice")
            monomials = [chart.monomial(row,(sum(w)+1).bit_length(),y) for row in block["rows"]]
            recipes = block["recipes"]
            if len(set(monomials)) != len(recipes) or len(monomials)!=len(recipes) or not recipes:
                raise ValueError("The determinant must be square with distinct rows")
            columns = []
            for recipe in recipes:
                if len(recipe)<2 or any(type(i)!=int or not 0<=i<len(factors) for i in recipe):
                    raise ValueError("A witness must be a proper product of the listed traces")
                degrees = [factors[i][0] for i in recipe]
                if tuple(map(sum,zip(*degrees,strict=True)))!=w or sum(factors[i][1] for i in recipe)!=y:
                    raise ValueError("A product has the wrong weight or length")
                poly = {():1}
                for i in recipe:
                    poly = multiply(poly,factors[i][2],chart.odd)
                columns.append([poly.get(m,0) for m in monomials])
            determinants = [int(nmod_mat([[v%p for v in col] for col in columns], p).det())
                            for p in (1000003,1000033)]
            if not all(determinants) or determinants[0]!=block["determinant"]:
                raise ArithmeticError(("A reconstructed determinant differs", w, y))
            by_length[y] = [len(columns),*determinants]
        return by_length
    finally:
        chart.trace.cache_clear()
        chart.evaluate.cache_clear()


def check(repository,data,packet):
    record = read(packet)
    n, q = record["colours"], record["degree"]
    if (n,q) not in ((3,11),(4,10)) or record["prime"]!=1000003:
        raise ValueError("Invalid mixed product scope")
    for file, checksum in record["input_sha256"].items():
        if Path(file).name!=file or digest(data/file)!=checksum:
            raise ValueError(("Changed input",file))
    base = data/f"su{n}-product-quotient-window.json"
    if (record["input_sha256"].get(base.name)!=digest(base)
            or read(base.with_name(base.stem+"-review.json"))["packet_sha256"]!=digest(base)):
        raise ValueError("The preceding product quotients lack their matching review")
    previous = {tuple(s):k for s,k in read(base)["diagram_codimensions"] if sum(s)==q}
    known = dict(previous)
    if n==3:
        exterior = data/"su3-rectangle-translation-quotient.json"
        if record["input_sha256"].get(exterior.name)!=digest(exterior) or read(exterior)["quotient_total"]!=512:
            raise ValueError("The exterior seed input differs")
    colour = colour_traces(repository)
    from exact_dims import character, partitions
    su = native(repository)
    weights = [tuple(face["weight"]) for face in record["faces"]]
    if (len(set(weights))!=len(weights) or not weights
            or any(min(w)<0 or len(w)!=5 or sum(w)!=q for w in weights)):
        raise ValueError("Invalid witness weights")
    chars = cycle_characters(q,weights,character)
    checked = []
    for w,face in zip(weights,record["faces"],strict=True):
        by_length = check_weight(su,n,face)
        rank = sum(v[0] for v in by_length.values())
        cohomology = 0
        for s,m in chars[w].items():
            # The full-degree Cartan-injectivity certificate places all surviving
            # classes at parity (-1)^Y. The two finite Euler sums then add.
            cohomology += m*sum(p*(-1)**y*c for y in range(q+1)
                                for p,c in polarized_column(n,s,y,colour,character).items())
        required = {s:known.get(s,int(n==3 and s==(5,5,1))) for s in chars[w]}
        residual = sum(m*required[s] for s,m in chars[w].items())
        if (cohomology!=rank+residual or (cohomology,rank,residual)
                !=(face["cohomology"],face["product_lower"],face["quotient"])):
            raise ArithmeticError(("The native Euler bounds and explicit columns do not meet", w))
        known.update(required)
        checked.append(dict(weight=w,cohomology=cohomology,products=rank,quotient=residual,
                            length_rank_and_determinants=by_length))
    shapes = {s for s in partitions(q) if len(s)<3 or s[2]<=3}
    if (known.keys()!=shapes or record["all_diagrams"]!=[[list(s),known[s]] for s in sorted(shapes)]
            or record["new_diagrams"]!=[[list(s),known[s]] for s in sorted(shapes-previous.keys())]):
        raise ArithmeticError("The complete Taylor quotient inventory differs")
    return dict(colours=n,degree=q,packet_sha256=digest(packet),diagrams=len(shapes),faces=checked)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--packet",type=Path,required=True)
    destination = parser.add_mutually_exclusive_group(required=True)
    destination.add_argument("--out",type=Path)
    destination.add_argument("--verify",type=Path)
    args = parser.parse_args()
    result = check(args.repository.resolve(),args.data,args.packet)
    raw = (json.dumps(result,indent=2)+"\n").encode()
    if args.out:
        args.out.write_bytes(raw)
    elif args.verify.read_bytes()!=raw:
        raise ArithmeticError("The explicit product verification receipt differs")
    print(result["colours"],result["diagrams"])
