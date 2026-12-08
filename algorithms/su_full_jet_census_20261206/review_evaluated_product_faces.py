"""Rebuild diagonal trace evaluations in ordered exterior coordinates and check both primes."""
import argparse
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha1, shake_256
from itertools import combinations
import json
from pathlib import Path

from flint import nmod_mat
from bmn_sources import SOURCE_BLOBS
from cochain_dimensions import colour_traces
from degree_ten_census import digest, read
from low_levels import native
from review_cartan_dressings import CoordinateCheck
from review_exact_window_charges import cycle_characters
from review_mixed_product_faces import factor_table

PRIMES=(1000003,1000033)
MODULUS=PRIMES[0]*PRIMES[1]


def coordinates(sample,lanes,variables):
    count=len(variables)
    raw=shake_256(("unitary-products/%d/%d"%(lanes,sample)).encode("ascii")).hexdigest(8*count)
    return [(1+int(raw[i:i+8],16),int(raw[i+8:i+16],16)%lanes) for i in range(0,len(raw),16)]


@cache
def wedge(left,right):
    if set(left).intersection(right):
        return (),0
    sign=(-1)**sum(i>j for i in left for j in right)
    return tuple(sorted(left+right)),sign


def multiply(left,right):
    out=Counter()
    for a,c in left.items():
        for b,d in right.items():
            row,sign=wedge(a,b)
            if sign:
                out[row]+=sign*c*d
    return {k:v%MODULUS for k,v in out.items() if v%MODULUS}


def factor_values(chart,table,sample,lanes):
    values=coordinates(sample,lanes,chart.variables)

    @cache
    def monomial(word):
        coeff=1
        labels=[]
        for v in word:
            c,lane=values[v]
            coeff=coeff*c%MODULUS
            if v in chart.odd:
                if lane in labels:
                    return (),0
                labels.append(lane)
        inversions=sum(a>b for i,a in enumerate(labels) for b in labels[i+1:])
        return tuple(sorted(labels)),(-1)**inversions*coeff

    result=[]
    for _,_,polynomial in table:
        out=Counter()
        for word,c in polynomial.items():
            row,value=monomial(word)
            out[row]+=c*value
        result.append({k:v%MODULUS for k,v in out.items() if v%MODULUS})
    monomial.cache_clear()
    return result


def check_kernel(repository, data, source, n, weight, witness):
    if n != 3 or sum(weight) != 12 or source is None:
        raise ValueError("This kernel requires the pinned degree-twelve three-colour calculation")
    raw = source.read_bytes()
    if sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest() != SOURCE_BLOBS[n]:
        raise ValueError("The derivative-free graviton source differs")
    singlet, = [row for row in json.loads(raw)["columns"] if row["lam"] == [4,4,4]]
    sector, = [row for row in singlet["sectors"] if row["twoJ"] == 3]
    if not singlet["all_checks"] or not sector["check"] or (sector["h"],sector["grav"]) != (1,1):
        raise ArithmeticError("The length-nine singlet is not certified as a graviton product")
    path = data/"su3-degree12-restriction.json"
    narrow = read(path)
    if (narrow["upstream_git_blob"] != SOURCE_BLOBS[n]
            or read(data/"narrow-character-review.json")["su3_length_nine_diagonal_singlets"] != 0):
        raise ArithmeticError("The independent Cartan singlet exclusion differs")
    balanced, = [row for row in narrow["native"] if row["weight"] == [0,0,4,4,4]]
    length, = [row for row in balanced["lengths"] if row["length"] == 9]
    if length["finite"]-length["incoming"]-length["outgoing"] != length["cartan_rank"]+1:
        raise ArithmeticError("The native rank difference in the balanced charge differs")
    colour_traces(repository)
    from exact_dims import character
    diagram = (3,3,3,3)
    multiplicity = cycle_characters(12,[weight],character)[weight].get(diagram,0)
    if not multiplicity or witness != dict(length=9, diagram=list(diagram), multiplicity=multiplicity,
                                             input_sha256=digest(path)):
        raise ArithmeticError("The transported diagonal kernel has different multiplicity")
    return multiplicity


def check_face(su,n,face,dimension,kernel_rank=0):
    w=tuple(face["weight"])
    lanes=face["lanes"]
    if lanes<1 or face["samples"]<1:
        raise ValueError("Missing diagonal evaluation points")
    flavours=[i for i,v in enumerate(w[2:]) if v]
    letters=[(a,b,slots) for a in range(w[0]+1) for b in range(w[1]+1)
             for k in range(len(flavours)+1) for slots in combinations(flavours,k) if a or b or slots]
    chart=CoordinateCheck(None,n,w,letters)
    table=factor_table(su,chart,face["factors"])
    chart.trace.cache_clear()
    chart.evaluate.cache_clear()
    seen=set()
    receipts=[]
    for block in face["lengths"]:
        y=block["length"]
        recs=[tuple(column) for column in block["products"]]
        rows=[tuple(v) for v in block["rows"]]
        rank=len(recs)
        if (y in seen or rank!=len(set(rows)) or len(rows)!=rank
                or len(set(recs))!=rank or not rank or y not in range(1,sum(w)+1)):
            raise ValueError("Invalid length or repeated minor coordinate")
        seen.add(y)
        for rec in recs:
            if len(rec)<2 or any(type(i)!=int or not 0<=i<len(table) for i in rec):
                raise ValueError("A selected column is not a proper product")
            if (tuple(map(sum,zip(*(table[i][0] for i in rec),strict=True)))!=w
                    or sum(table[i][1] for i in rec)!=y):
                raise ValueError("A product has different charges or length")
        blocks=defaultdict(dict)
        for j,(sample,mask) in enumerate(rows):
            if not 0<=mask<1<<lanes or not 0<=sample<face["samples"]:
                raise ValueError("Unknown exterior coefficient or sample")
            blocks[sample][tuple(i for i in range(lanes) if (mask>>i)&1)]=j
        matrices=[nmod_mat(rank,rank,p) for p in PRIMES]
        for sample,where in blocks.items():
            evaluated=factor_values(chart,table,sample,lanes)
            @cache
            def value(rec):
                if len(rec)==1:
                    return evaluated[rec[0]]
                return multiply(evaluated[rec[0]],value(rec[1:]))
            for j,rec in enumerate(recs):
                poly=value(rec)
                for mask,c in poly.items():
                    if mask in where:
                        i=where[mask]
                        for prime_index,p in enumerate(PRIMES):
                            matrices[prime_index][i,j]=c%p
            value.cache_clear()
        det=[int(matrix.det()) for matrix in matrices]
        del matrices
        if not all(det) or det[0]!=block["determinant"]:
            raise ArithmeticError(("A product determinant differs",w,y,det))
        receipts.append([y,rank,*det])
    ranks={y:k for y,k,*_ in receipts}
    if kernel_rank:
        ranks[9] = ranks.get(9,0) + kernel_rank
    if (sum(ranks.values())!=dimension or
            [ranks.get(y,0) for y in range(sum(w)+1)]!=face["cohomology_by_length"]):
        raise ArithmeticError("The explicit products do not span the certified classical dimension")
    result = dict(weight=w,dimension=dimension,length_ranks_and_determinants=receipts)
    if kernel_rank:
        result["independent_kernel_products"] = {"length":9,"rank":kernel_rank}
    return result


def check(repository,data,charges,packet,source=None):
    result=read(packet)
    n=result["colours"]
    classical=read(charges)
    detail=charges.with_name(charges.stem+"-review.json")
    if (n!=classical["colours"] or classical["derivative_free_blob"]!=SOURCE_BLOBS[n]
            or result["derivative_free_blob"]!=SOURCE_BLOBS[n]
            or read(detail)["packet_sha256"]!=digest(charges) or result["prime"]!=PRIMES[0]):
        raise ValueError("Unexpected native cohomology or determinant input")
    expected = set(classical["input_sha256"]) - {f"su{n}-cochains.csv.gz", f"su{n}-taylor-page-indices.json",
                                                  f"su{n}-rotation-page-indices.json"}
    if "cartan_exclusions" in classical:
        name = classical["cartan_exclusions"]["certificate"]
        if Path(name).name != name or Path(name).suffix != ".json":
            raise ValueError("Invalid Cartan certificate name")
        cartan = data/name
        review = cartan.with_stem(cartan.stem+"-review")
        if (classical["input_sha256"].get(name) != digest(cartan)
                or classical["input_sha256"].get(review.name) != digest(review)
                or read(review)["packet_sha256"] != digest(cartan)):
            raise ValueError("The final-page certificate differs from the reviewed charge calculation")
        # Cartan exclusions determine page survival. The classical length bounds predate them.
        expected.difference_update((name,review.name))
    if set(result["input_sha256"]) != expected:
        raise ValueError("The determinant packet omits or changes a length input")
    for name,value in result["input_sha256"].items():
        if (Path(name).name!=name or digest(data/name)!=value
                or classical["input_sha256"].get(name)!=value):
            raise ValueError(("A length input differs from the reviewed cohomology",name))
    known={tuple(w):v for w,v,_ in classical["exact_ordinary_charges"]}
    ws=[tuple(f["weight"]) for f in result["faces"]]
    if len(set(ws))!=len(ws) or not ws:
        raise ValueError("Repeated or missing product face")
    su=native(repository)
    receipts=[]
    for w,face in zip(ws,result["faces"],strict=True):
        extra = face.get("proper_products_in_cartan_kernel")
        kernel_rank = 0 if extra is None else check_kernel(repository,data,source,n,w,extra)
        receipts.append(check_face(su,n,face,known[w],kernel_rank))
    return dict(colours=n,packet_sha256=digest(packet),charges_sha256=digest(charges),
                charge_review_sha256=digest(detail),
                faces=receipts)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","charges","packet"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--source",type=Path,help="Pinned derivative-free graviton ranks for transported kernels")
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a=p.parse_args()
    r=check(a.repository.resolve(),a.data,a.charges,a.packet,a.source)
    raw=(json.dumps(r,indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(raw)
    elif a.verify.read_bytes()!=raw:
        raise ArithmeticError("The independently evaluated product determinants differ")
    print([f["dimension"] for f in r["faces"]])
