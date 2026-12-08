"""Check every native source coordinate and directly evaluate selected whole colour assignments over Q."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from math import comb, factorial, gcd, isqrt, lcm, prod
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from action import ExactFrame, PRIME
from shared_targets import read


def npy_pin(numbers):
    file = BytesIO()
    np.save(file,np.asarray(numbers,dtype="<u4"),allow_pickle=False)
    return sha256(file.getvalue()).hexdigest()


def terms_by_target(package, order, plan):
    name = f"Q{order}.json.gz"
    path = package/"quantum_source"/name
    if sha256(path.read_bytes()).hexdigest() != read(path.parent/"result.json")["files"][name]:
        raise ValueError("The original trace polynomial changed")
    species = {tuple(sorted((tuple(s),n) for s,n in t["profile"])):t["index"] for t in plan["targets"]}
    groups = defaultdict(dict)
    for c,encoded in read(path)["terms"]:
        word = tuple(tuple((u,v,tuple(theta)) for u,v,theta in trace) for trace in encoded)
        counts = Counter((len(theta),u+v) for trace in word for u,v,theta in trace)
        target = species[tuple(sorted(counts.items()))]
        if word in groups[target]:
            raise ValueError("Repeated source monomial")
        groups[target][word] = -Fraction(c)
    return groups


def nonzero_target(folder, frame, description, words, order, target, take, source_pin, kernel_pin):
    from fortuity.hwcoh.evalg import table
    key = f"{order}-{target}"
    receipt = read(folder/f"{key}-bound.json")
    exact = read(folder/f"{key}.json.gz")
    nums,den = exact["numerators"],exact["denominator"]
    if ((exact["order"],exact["target"],exact["dimension"]) != (order,target,description["dimension"])
            or len(nums) != frame.ncols or exact["width"] != len(nums) or exact["source_terms"] != len(words)
            or den < 1 or gcd(den,*nums) != 1):
        raise ValueError("Incomplete rational source row")
    d = lcm(*(v.denominator for v in words.values()))
    length, = {sum(map(len,w)) for w in words}
    f = description["fermions"]
    fields = sha256()
    actual_height = 0
    for letter in sorted(frame.L):
        # Only the first two diagonal entries are independently lifted.
        lifted = frame.L[letter][1].astype("<i8", copy=True)
        lifted[...,2,2] = -lifted[...,0,0] - lifted[...,1,1]
        actual_height = max(actual_height, int(np.max(np.abs(lifted))))
        fields.update(lifted.tobytes())
    absolute_sum = sum(abs(int(v*d)) for v in words.values())
    bound = (3*actual_height)**length * factorial(f) * absolute_sum
    primes = receipt["CRT_primes"]
    registered = {"order":order, "target":target, "terms":len(words), "native_coordinates":len(nums),
                  "exterior_degree":f, "trace_length":length, "source_denominator":d,
                  "coordinate_denominator":den, "largest_field_entry":actual_height,
                  "sum_absolute_integer_coefficients":absolute_sum, "nonzero_coordinates":sum(bool(n) for n in nums),
                  "coordinate_sha256":sha256(json.dumps(nums,separators=(",",":")).encode()).hexdigest()}
    if any(receipt[k] != v for k,v in registered.items()):
        raise ArithmeticError("The source bound receipt describes a different integral polynomial")
    if (not primes or len(set(primes)) != len(primes) or any(p<3 or any(p%i == 0 for i in range(2,isqrt(p)+1)) for p in primes)
            or str(bound) != receipt["integer_evaluation_bound"] or str(prod(primes)) != receipt["CRT_modulus"]
            or prod(primes) <= 2*bound or d % den):
        raise ArithmeticError("The certified modulus or integer bound is insufficient")
    integers = [(d//den)*n for n in nums]
    if any(abs(x)>bound for x in integers):
        raise ArithmeticError("Reconstructed integer outside the proven interval")
    for p in primes:
        packet = read(folder/"residues"/key/f"{p}.json.gz")
        expected = {"source":source_pin, "kernel":kernel_pin, "fields":fields.hexdigest(),
                    "prime":p, "denominator":d, "order":order, "target":target}
        if (packet["inputs"] != expected
                or [x % p for x in integers] != packet["values"]):
            raise ArithmeticError("The proposed rational vector fails a recorded full residue")
    samples = list(range(frame.P)) if take == 0 or take >= frame.P else sorted(
        {j*(frame.P-1)//max(take-1,1) for j in range(take)})
    small = SimpleNamespace(P=len(samples),k=frame.k,ncols=len(samples)*comb(frame.k,f),
                            L={letter:(parity,m[samples]) for letter,(parity,m) in frame.L.items()})
    e, direct = ExactFrame(small,table).evaluate(words)
    width = comb(frame.k,f)
    selected = [n for j in samples for n in nums[j*width:(j+1)*width]]
    if len(selected) != len(direct) or any(u*den != v*e for u,v in zip(direct,selected,strict=True)):
        raise ArithmeticError("The independent integer matrix products differ from the reconstruction")
    return nums,den,{"order":order,"target":target,"source_terms":len(words),"native_coordinates":frame.ncols,
                    "denominator":den,"nonzero":sum(bool(x) for x in nums),"checked_prime_entries":len(nums)*len(primes),
                    "colour_points_checked_directly":samples,"direct_rational_coordinates":len(direct)}


def verify(repository,folder,take):
    package = repository/"algorithms/su3_independent_prime_20261118"
    ref = read(repository/"data/N4_SU3_j30_independent_residuals_20261118.json")
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    import su3_correction_map_v2 as first
    import su3_second_correction_map_v1 as second
    kernel = runtime/"trace_frame_bmn_rank_threadsafe_v1.cpp"
    kernel_pin = sha256(kernel.read_bytes()).hexdigest()
    if kernel_pin != read(package/"SOURCE_MANIFEST.json")[kernel.relative_to(package).as_posix()]:
        raise ValueError("The modular trace kernel changed")
    result = []
    totals = []
    for order,name in ((1,"su3_correction_profiles_v1.json"),(2,"su3_second_correction_profiles_v1.json")):
        plan = read(runtime/name)
        groups = terms_by_target(package,order,plan)
        source_pin = read(package/"quantum_source/result.json")["files"][f"Q{order}.json.gz"]
        records = [r for r in ref["targets"] if r["equation"] == order]
        if sorted(r["target"] for r in records) != sorted(t["index"] for t in plan["targets"]):
            raise ValueError("The native target inventory is incomplete")
        count = total = zeros = 0
        for record in records:
            t,width = record["target"],record["coordinates"]
            if t in groups:
                desc = plan["targets"][t]
                frame = (first.target_frame(desc) if order == 1 else second.target_frame(plan,t))[0]
                nums,den,review = nonzero_target(folder,frame,desc,groups[t],order,t,take,source_pin,kernel_pin)
                row = [v % PRIME * pow(den,-1,PRIME) % PRIME for v in nums]
                result.append(review)
                zeros += width-review["nonzero"]
            else:
                row = [0]*width
                zeros += width
            if len(row) != width or npy_pin(row) != record["rhs_sha256"]:
                raise ArithmeticError("Mismatch with an original production RHS digest")
            total += width
            count += 1
        totals.append({"order":order,"target_profiles":count,"native_coordinates":total,"zero_coordinates":zeros})
    return {"orders":totals,"nonzero_profiles":result,"original_file_digests_verified":sum(t["target_profiles"] for t in totals)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--folder",type=Path,default=Path(__file__).with_name("data")/"native-rhs")
    parser.add_argument("--points",type=int,default=2,help="Integer colour assignments per nonzero target, zero for all")
    parser.add_argument("--write",type=Path)
    a = parser.parse_args()
    if a.points < 0:
        parser.error("The point count must be nonnegative")
    raw = json.dumps(verify(a.repository.resolve(),a.folder,a.points),indent=2)+"\n"
    if a.write:
        a.write.write_text(raw)
    print(raw,end="")
