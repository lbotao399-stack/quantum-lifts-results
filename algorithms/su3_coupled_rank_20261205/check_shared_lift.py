"""Match each original prime on withheld pivots and lift a shared solution to the third prime power."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from check_shared_targets import original_targets
from prime_lift import native_vectors, PRIMES
from shared_targets import PRIME, read, recover, write


def residue(value, modulus):
    q = Fraction(value)
    return (q.numerator % modulus)*pow(q.denominator,-1,modulus) % modulus


def check(repository, actions, rhs, folders, joint, output):
    report, chart = read(joint/"result.json"), read(joint/"chart.json.gz")
    native, _ = native_vectors(repository)
    pivots = chart["pivots"]
    free = sorted(set(chart["active"])-set(pivots))
    given = {i:int(native[i]) for i in free}
    vector = recover(folders,joint,given)
    comparisons = []
    for p in PRIMES:
        remainders = [residue(vector.get(i,0),p) for i in pivots]
        if any(v != int(native[i]) % p for i,v in zip(pivots,remainders,strict=True)):
            raise ArithmeticError("A masked original coefficient failed at a production prime")
        comparisons.append({"prime":p,"masked_coefficients":len(pivots),"nonzero":sum(bool(v) for v in remainders)})
    higher = recover(folders,joint,{i:v%(PRIME**3) for i,v in given.items()},PRIME**3)
    if any(higher.get(i,0) != residue(vector.get(i,0),PRIME**3) for i in chart["active"]):
        raise ArithmeticError("The lifted digits failed the independent exact rational solution")
    reviewed, native_minor = original_targets(repository/"algorithms/su3_independent_prime_20261118",
        repository/"data/N4_SU3_j30_independent_residuals_20261118.json", actions,rhs,report,pivots,vector)
    # With all other input coefficients prescribed by the three archived residues, these
    # exact pivot coefficients specify the whole rational example without a dense map.
    packet = {"free_assignment":"least nonnegative simultaneous residues at the three production primes",
              "pivots":[[i,str(vector.get(i,0))] for i in pivots]}
    write(output,packet)
    return {"joint_rank":len(pivots),"active_free_coordinates":len(free),"reconstructed_at_three_primes":comparisons,
            "third_power_modulus":PRIME**3,"third_power_coordinates_checked":len(chart["active"]),
            "nonzero_second_digits_on_pivots":sum(bool((higher.get(i,0)//PRIME)%PRIME) for i in pivots),
            "nonzero_third_digits_on_pivots":sum(bool(higher.get(i,0)//(PRIME**2)) for i in pivots),
            "exact_original_residual_coordinates":sum(t["zero_rational_residuals"] for t in reviewed),
            "verified_native_matrices":sum(t["verified_production_matrices"] for t in reviewed),
            "original_minor_mod_1000033":native_minor,"vector_file_sha256":sha256(output.read_bytes()).hexdigest()}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repository","actions","rhs","folder","vector"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--charts",type=Path,nargs="+",required=True)
    p.add_argument("--write",type=Path)
    a = p.parse_args()
    result = check(a.repository,a.actions,a.rhs,a.charts,a.folder,a.vector)
    raw = json.dumps(result,indent=2)+"\n"
    if a.write:
        a.write.write_text(raw)
    print(raw,end="")
