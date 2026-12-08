"""Exact maximal-length cohomology and all incoming correction-fibre dimensions for SU(N)."""
import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path

from inventory import centralizer, compute, partitions


def cartan_power(n, cycles, degree, odd):
    """Coefficient of the symmetric or exterior power of the traceless diagonal representation."""
    coeff = [1]+[0]*degree
    for k in cycles:
        if odd:
            sign = (-1)**(k-1)
            for j in range(degree,k-1,-1):
                coeff[j] += sign*coeff[j-k]
        else:
            for j in range(k,degree+1):
                coeff[j] += coeff[j-k]
    if sum(cycles)!=n:
        raise ValueError("The permutation has a different number of colours")
    if odd:
        return sum((-1)**i*coeff[degree-i] for i in range(degree+1))
    return coeff[degree] - (coeff[degree-1] if degree else 0)


def diagonal_dimension(n, weight):
    answer = Fraction()
    for cycles in partitions(n):
        value = 1
        for index, degree in enumerate(weight):
            value *= cartan_power(n,cycles,degree,index<2)
        answer += Fraction(value,centralizer(cycles))
    if answer.denominator != 1 or answer < 0:
        raise ArithmeticError("Invalid Cartan invariant multiplicity")
    return int(answer)


def incoming(n, target):
    if len(target)!=5 or min(target)<0 or n<3:
        raise ValueError("Expected SU(N), N at least three, and five nonnegative target degrees")
    from inventory import profiles, multiplicity
    rows = []
    for r in range(min(target[:2])+1):
        weight = [target[0]-r,target[1]-r,*(k+r for k in target[2:])]
        spaces = []
        for deficit in (1,0):
            dimension = 0
            for profile in profiles(weight,deficit):
                kind = tuple(sorted((m,len(l[2])%2==0) for l,m in Counter(profile).items()))
                dimension += multiplicity(n,kind)
            spaces.append(dimension)
        cohomology = diagonal_dimension(n,weight)
        rank = spaces[1]-cohomology
        if rank < 0 or spaces[0]<rank:
            raise ArithmeticError("Invalid native dimensions")
        rows.append({"order":r,"weight":weight,"source_length":sum(weight)-1,
                     "source_cochains":spaces[0],"target_cochains":spaces[1],
                     "classical_rank":rank,"target_classes":cohomology,
                     "homogeneous_correction_dimension":spaces[0]-rank})
    return {"group":f"SU({n})","target":target,"maximum_incoming_order":len(rows)-1,
            "incoming_ranks":[0]*(len(rows)-1),"grades":rows,
            "fixed_leading_source_completion_dimensions":[
                sum(row["homogeneous_correction_dimension"] for row in rows[:r])
                for r in range(len(rows))]}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--colours",type=int,required=True)
    parser.add_argument("--target",type=int,nargs=5,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=incoming(args.colours,args.target)
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    for row in result["grades"]:
        print(row["order"],row["source_cochains"],row["classical_rank"],row["homogeneous_correction_dimension"],row["target_classes"])
