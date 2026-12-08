"""Rebuild the Jacobi matrix from the independently archived adjoint structure constants."""
import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import random
import sys

from flint import fmpz_mat

HERE=Path(__file__).resolve().parent
ADJOINT=HERE.parent/"f4_native_checkpoint_20261204/adjoint_native/adjoint52.json.gz"


def verify():
    data=json.loads(gzip.decompress((HERE/"native.json.gz").read_bytes()))
    raw=ADJOINT.read_bytes()
    if sha256(raw).hexdigest()!="73891f9975628604fa96c5049cb56f9cb77252f8e68bd48e8f60692f89b012e6":
        raise ValueError("Native adjoint input changed")
    adjoint=json.loads(gzip.decompress(raw))["scientific"]
    rng=random.Random(data["seed"])
    first=[[rng.randrange(-3,4) for _ in range(52)] for _ in range(4)]
    pairs=list(combinations(range(4),2))
    triples=list(combinations(range(4),3))
    result=[[0]*312 for _ in range(208)]
    for triple_id,triple in enumerate(triples):
        for slot,letter in enumerate(triple):
            pair=triple[:slot]+triple[slot+1:]
            offset=52*pairs.index(pair)
            for colour,constants in enumerate(adjoint["matrices"]):
                factor=first[letter][colour]*(-1)**slot
                for output,input_index,numerator,denominator in constants:
                    if denominator!=1:
                        raise ArithmeticError("Nonintegral adjoint coefficient")
                    result[52*triple_id+output][offset+input_index]+=factor*numerator
    if result!=data["native_matrix"]:
        raise ArithmeticError("Independent Jacobi coefficient matrix differs")
    rows,cols=data["source_rows"],data["target_columns"]
    if rows!=list(range(208)) or len(set(cols))!=208:
        raise ArithmeticError("Incomplete source minor")
    matrix=fmpz_mat([[result[i][j] for j in cols] for i in rows])
    determinant=int(matrix.det())
    if not determinant or determinant%1009!=data["determinant"]:
        raise ArithmeticError("The integer minor fails")
    # A second independent dimension calculation separates the flavour of the third jet.
    sys.path.insert(0,str(HERE.parent/"f4_scalar_product_fate_20261205"))
    from characters import centralizer, character, partitions, singlet_trace
    from fractions import Fraction
    shape=(4,4,4,2)
    dimension=Fraction()
    for cycles in partitions(11):
        for extra in partitions(3):
            exterior_sign=(-1)**(3-len(extra))
            dimension+=Fraction(exterior_sign*singlet_trace(tuple(sorted((*cycles,1))))*
                                character(shape,tuple(sorted(cycles+extra))),
                                centralizer(cycles)*centralizer(extra))
    if dimension!=904:
        raise ArithmeticError("Third-jet character dimension changed")
    return {"native_coefficients_checked":208*312,"original_minor_order":208,
            "integer_determinant":str(determinant),"determinant_mod_1009":determinant%1009,
            "one_third_jet_source_dimension":int(dimension),"one_third_jet_image_rank":int(dimension)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",type=Path)
    args=parser.parse_args()
    receipt=verify()
    if args.write:
        args.write.write_text(json.dumps(receipt,indent=2)+"\n")
    elif receipt!=json.loads((HERE/"verification.json").read_bytes()):
        raise ArithmeticError("The independent Jacobi receipt differs")
    print(json.dumps({k:v for k,v in receipt.items() if k!="integer_determinant"}))
