"""Evaluate every independent eleven-colour relation on the full 257-coordinate correction target."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import fmpq_mat


PINS={
    "relations11":"8b81bd8bb9492a210befee3460d0d7ed6e6e5435596fb6caf18c1c0678994867",
    "second":"a6a6fcc6a31f3100a3f815875fece6f070544c7bbad36de06dcb1baf66ee8ef0",
    "forward":"654040dd2f493e3a181117a4e5ba90b38a8512451a3abe0dfa3974af7ce37d27",
    "adjoint":"7ab0ef8e607689f15cb4123f22df85e93216f49d2e7663e6c135b9eef13caa03",
    "first":"6241cb942be9f569526508682b1f420cb072b16a08a7f53ec4663bbe2ebe6717",
}


def read(directory,name):
    raw=(directory/(name+".json.gz")).read_bytes()
    if sha256(raw).hexdigest()!=PINS[name]:
        raise ValueError("Different native input "+name)
    return json.loads(gzip.decompress(raw))


def build(repository,method,out):
    base=repository/"algorithms/dual_singlets_20261118"
    sys.path.insert(0,str(base))
    from orthogonal_glueball_relation_span import determinant
    from orthogonal_glueball_cartan_basis import matrix
    from terminal_commutators import words
    directory=base/"orthogonal_glueballs/so11_j36"
    inventory=read(directory,"relations11")
    tests=read(directory,"second")["cases"]["11"]["dual"]["scores"]
    sites=words((4,4,2,2,2))
    bridge=matrix(6) if method=="ordered" else None
    rows=[]
    for entry in inventory["independent"]:
        relation=determinant(6,entry["spec"])
        if relation.pf_degree<=11:
            raise ArithmeticError("The purported finite relation survives the colour cutoff")
        if method=="sites":
            values=[str(relation.cartan(w)) for w in sites]
            score=sum(Fraction(c)*relation.coefficient(tuple(map(tuple,w))) for w,c in tests)
            probes=[str(relation.coefficient(tuple(map(tuple,w)))) for w in inventory["probes"]]
            if probes!=entry["probe_values"]:
                raise ArithmeticError("Native ordered probes differ from the rank certificate")
        else:
            first=fmpq_mat([[str(relation.commuting_coefficient(w)) for w in sites]])
            values=[str(v) for v in (first*bridge).tolist()[0]]
            functional=inventory["site_functional"]
            score=sum(Fraction(values[i])*Fraction(v) for i,v in zip(functional["columns"],functional["weights"],strict=True))
        relation.clear()
        rows.append({"native_index":entry["index"],"commuting_coordinates":values,"second_pairing":str(score)})
        print(method,len(rows),entry["index"],flush=True)
    out.write_text(json.dumps(rows,separators=(",",":"))+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--method",choices=("sites","ordered"),required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    build(args.repository,args.method,args.out)
