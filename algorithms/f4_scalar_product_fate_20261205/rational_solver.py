"""Exact solutions in the original scalar-source basis, with all 249 free directions."""
import argparse
from fractions import Fraction
import gzip
import json
from pathlib import Path

from flint import fmpq, fmpq_mat

HERE = Path(__file__).resolve().parent


class ScalarAction:
    def __init__(self):
        data = json.loads(gzip.decompress((HERE/"data/action.json.gz").read_bytes()))
        self.rows = fmpq_mat([[fmpq(v,d) for v in row]
                              for row,d in zip(data["row_numerators"],data["row_denominators"])])
        self.pivots = data["independent_source_rows"]
        self.free = [i for i in range(315) if i not in self.pivots]
        self.functional = data["primitive_evaluation_covector"]
        self.image = fmpq_mat([[self.rows[i,j] for j in range(67)] for i in self.pivots])
        minor = fmpq_mat([[self.rows[i,j] for j in range(66)] for i in self.pivots])
        self.inverse = minor.inv()

    def primitive(self, values):
        target = fmpq_mat([values])
        if target.ncols() != 67:
            raise ValueError("Expected 67 values in native evaluation order")
        obstruction = sum(target[0,i]*v for i,v in enumerate(self.functional))
        if obstruction:
            return obstruction,None
        coefficients = fmpq_mat([[target[0,j] for j in range(66)]])*self.inverse
        if coefficients*self.image != target:
            raise ArithmeticError("Rational primitive failed on the complete target")
        result = [fmpq(0)]*315
        for j,i in enumerate(self.pivots):
            result[i] = coefficients[0,j]
        return obstruction,result

    def homogeneous(self):
        restricted = fmpq_mat([[self.rows[i,j] for j in range(66)] for i in self.free])
        coefficients = restricted*self.inverse
        rhs = fmpq_mat([[self.rows[i,j] for j in range(67)] for i in self.free])
        if coefficients*self.image != rhs:
            raise ArithmeticError("A free direction has a nonzero exact image")
        directions = []
        for j,i in enumerate(self.free):
            sparse = [[i,1,1]]
            for k,p in enumerate(self.pivots):
                value = -coefficients[j,k]
                if value:
                    sparse.append([p,int(value.numerator),int(value.denominator)])
            directions.append(sparse)
        return directions


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-kernel",type=Path)
    parser.add_argument("--values",type=Path,help="JSON array of 67 integer or rational-string values")
    args = parser.parse_args()
    action = ScalarAction()
    if args.values:
        values = [Fraction(str(v)) for v in json.loads(args.values.read_bytes())]
        obs,solution = action.primitive([fmpq(v.numerator,v.denominator) for v in values])
        print(json.dumps({"functional":str(obs),"particular_source":None if solution is None else
                          [str(c) for c in solution]}))
    else:
        directions = action.homogeneous()
        raw = (json.dumps(directions,separators=(",",":"))+"\n").encode()
        if args.write_kernel:
            args.write_kernel.write_bytes(gzip.compress(raw,mtime=0))
        elif raw != gzip.decompress((HERE/"data/kernel.json.gz").read_bytes()):
            raise ArithmeticError("Published homogeneous family differs")
        print(json.dumps({"free_source_directions":len(directions),"exact_zero_coordinates":len(directions)*67}))
