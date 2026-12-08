"""Verify the joint native frame of the two-second-jet predecessor and its flavour couplings."""
import argparse
from collections import Counter
from hashlib import sha256
import gzip
from itertools import accumulate
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

from flavour import highest_two
from traces import P, SECTORS

HERE = Path(__file__).resolve().parent


def source_columns(shape, parity):
    shape = tuple(map(int,shape))
    padded = shape + (0,)*(4-len(shape))
    top = tuple(tuple(range(sum(v>i for v in shape))) for i in range(shape[0]))
    rule = highest_two(shape,parity)
    pivot = tuple(map(tuple,rule["leading_mark_pair"]))
    at_top = [(c,tuple(map(tuple,columns))) for c,marks,columns in rule["terms"]
              if tuple(map(tuple,marks))==pivot]
    if at_top != [(rule["leading_coefficient"],top)]:
        raise ArithmeticError("Highest colour coefficient cannot be recovered at the selected pair")
    # An explicit second action on individual exterior factors verifies the signs of the raising map.
    terms = {}
    for c,pair,columns in rule["terms"]:
        factors = tuple(map(tuple,[*columns,*pair]))
        terms[factors] = c
        weight = tuple(sum(i in col for col in columns) for i in range(4))
        if any(a>b for a,b in zip(accumulate(weight),accumulate(padded))):
            raise ArithmeticError("A first-jet weight lies above the highest weight")
    for i in (1,2,3):
        raised = Counter()
        for factors,c in terms.items():
            for j,column in enumerate(factors):
                for pos,value in enumerate(column):
                    if value!=i or i-1 in column:
                        continue
                    # Adjacent flavour labels leave the order of the remaining exterior slots fixed.
                    word = column[:pos]+(i-1,)+column[pos+1:]
                    raised[factors[:j]+(word,)+factors[j+1:]] += c
        if any(raised.values()):
            raise ArithmeticError("Explicit exterior raising map is nonzero")
    for factors,c in terms.items():
        if terms.get(factors[:-2]+(factors[-1],factors[-2]),0) != -parity*c:
            raise ArithmeticError("The complete two-marked polynomial has wrong orientation")
    return rule


def verify(folder, replays):
    ordered = sorted(SECTORS,key=lambda item:(item[1], tuple(accumulate(tuple(map(int,item[0]))+(0,)*(4-len(item[0]))))),
                     reverse=True)
    seen = {1:[],-1:[]}
    result = []
    determinant = 1
    for shape,parity in ordered:
        label = "sym" if parity==1 else "alt"
        path = folder/f"{shape}-{label}.json.gz"
        raw = path.read_bytes()
        bank = json.loads(gzip.decompress(raw))
        rule = source_columns(shape,parity)
        for earlier in seen[parity]:
            if any(tuple(map(tuple,marks))==earlier for _,marks,_ in rule["terms"]):
                raise ArithmeticError("The chosen ordinary-flavour order is not triangular")
        seen[parity].append(tuple(map(tuple,rule["leading_mark_pair"])))
        n = SECTORS[shape,parity]
        mat = np.asarray(bank["rows"],dtype=np.uint16)
        cols = bank["pivots"]
        if (n != bank["dimension"] or n!=len(bank["recipes"]) or bank["shape"]!=shape or bank["exchange"]!=parity
                or bank["prime"]!=P or len(cols)!=n or len(set(cols))!=n or mat.shape!=(n,52*len(bank["seeds"]))):
            raise ArithmeticError("A native two-jet source is incomplete")
        minor = int(nmod_mat(n,n,memoryview(np.ascontiguousarray(mat[:,cols]).ravel()),P).det())
        if not minor or minor!=bank["determinant"]:
            raise ArithmeticError("Native exterior colour minor failed")
        coefficient = rule["leading_coefficient"]
        # The ordered two-parameter evaluation contributes two. Adding its colour exchange
        # contributes a second two and eliminates the opposite colour symmetry type.
        determinant = determinant * minor * pow(4*coefficient,n,P) % P
        reviews = json.loads((replays/f"{shape}-{label}.json").read_bytes())
        if sum(x["rows"] for x in reviews)!=n or sum(x["entries"] for x in reviews)!=mat.size:
            raise ArithmeticError("Incomplete independent exterior reconstruction")
        for kind in ("graphs","traces"):
            matched = [record for record in reviews if record["kind"]==kind]
            expected = sum(("arms" in row) == (kind=="traces") for row in bank["recipes"])
            if (len(matched)!=1 or matched[0]["packet_sha256"]!=sha256(raw).hexdigest()
                    or matched[0]["rows"]!=expected or matched[0]["entries"]!=expected*mat.shape[1]
                    or matched[0]["determinant"]!=minor):
                raise ArithmeticError("An independent cochain receipt refers to a different frame")
        result.append({"shape":shape,"exchange":parity,"dimension":n,"minor":minor,"entries":int(mat.size),
                       "leading_pair":list(map(list,rule["leading_mark_pair"])),"leading_coefficient":coefficient})
    if sum(x["dimension"] for x in result)!=9103 or not determinant:
        raise ArithmeticError("Incomplete joint exterior frame")
    return {"sectors":result,"dimension":9103,"common_minor_mod_1009":determinant,
            "native_colour_entries":sum(x["entries"] for x in result),
            "full_predecessor_dimension":9103+904,
            "full_predecessor_minor_mod_1009":determinant*794%P}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=HERE/"data")
    ap.add_argument("--write",type=Path)
    args=ap.parse_args()
    receipt=verify(args.data,args.data/"review")
    if args.write:
        args.write.write_text(json.dumps(receipt,indent=2)+"\n")
    elif receipt!=json.loads((args.data/"joint.json").read_bytes()):
        raise ArithmeticError("Joint exterior certificate changed")
    print(json.dumps(receipt))
