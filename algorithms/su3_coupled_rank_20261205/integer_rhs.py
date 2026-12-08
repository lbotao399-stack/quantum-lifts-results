"""Recover the full rational source on an original traceless frame by bounded integer CRT."""
import argparse
import ctypes
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import comb, factorial, gcd, isqrt, lcm
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from action import PRIME, canonical_profile, npy_digest
from shared_targets import read, write


def primes_for_bound(bound):
    primes = [PRIME]
    product = PRIME
    candidate = 100000001
    while product <= 2*bound:
        while any(candidate % j == 0 for j in range(3,isqrt(candidate)+1,2)):
            candidate += 2
        primes.append(candidate)
        product *= candidate
        candidate += 2
    return primes


def source(package, order, target):
    runtime = package/"runtime/work/sp3-native.nosync"
    sys.path.insert(0,str(runtime))
    import sp_environment
    from sp_full_profiles import profile
    import su3_correction_map_v2 as first
    import su3_second_correction_map_v1 as second
    name = "su3_correction_profiles_v1.json" if order == 1 else "su3_second_correction_profiles_v1.json"
    plan = read(runtime/name)
    description = plan["targets"][target]
    frame = (first.target_frame(description) if order == 1 else second.target_frame(plan,target))[0]
    expected = canonical_profile(description["profile"])
    filename = f"Q{order}.json.gz"
    raw = (package/"quantum_source"/filename).read_bytes()
    pin = sha256(raw).hexdigest()
    if pin != read(package/"quantum_source/result.json")["files"][filename]:
        raise ValueError("Direct quantum source digest changed")
    words = []
    for c,raw_word in json.loads(gzip.decompress(raw))["terms"]:
        word = tuple(tuple((a,b,tuple(theta)) for a,b,theta in trace) for trace in raw_word)
        if profile(tuple(x for trace in word for x in trace)) == expected:
            words.append((word,-Fraction(c)))
    words.sort()
    if not words or any(x[0] == y[0] for x,y in zip(words,words[1:])):
        raise ValueError("Expected a nonempty profile of distinct source words")
    return frame,description,words,pin


def arrays(frame, words):
    alphabet = sorted(frame.L)
    ids = {x:j for j,x in enumerate(alphabet,1)}
    parities = [0]
    offsets = [0]
    fields = []
    used = 0
    for letter in alphabet:
        parity,values = frame.L[letter]
        integers = values.astype(np.int64)
        integers[...,2,2] = -integers[...,0,0]-integers[...,1,1]
        parities.append(parity)
        offsets.append(used)
        fields.append(integers.reshape(-1))
        used += integers.size
    data = bytearray()
    positions = [0]
    degree, = frame.degrees
    lengths = set()
    for word,_ in words:
        letters = [x for trace in word for x in trace]
        lengths.add(len(letters))
        if sum(parities[ids[x]] for x in letters) != degree:
            raise ArithmeticError("Wrong exterior degree")
        for trace in word:
            if len(trace) < 2:
                raise ValueError("A native traceless source has a singleton trace")
            data.extend(ids[x] for x in trace)
            data.append(0)
        positions.append(len(data))
    if len(lengths) != 1:
        raise ValueError("Expected homogeneous trace length")
    return (np.asarray(parities,dtype=np.int32),np.asarray(offsets,dtype=np.uint64),np.concatenate(fields),
            np.frombuffer(bytes(data),dtype=np.uint8),np.asarray(positions,dtype=np.uint64),lengths.pop())


def native(source_path, pin, prime, cache):
    if sha256(source_path.read_bytes()).hexdigest() != pin:
        raise ValueError("The native evaluator is outside the production manifest")
    cache.mkdir(parents=True,exist_ok=True)
    path = cache/f"trace-{pin[:16]}-{prime}.so"
    if not path.exists():
        with tempfile.TemporaryDirectory(dir=cache) as scratch:
            temp = Path(scratch)/"trace.so"
            subprocess.run(["c++","-std=c++17","-O3","-fPIC","-shared","-DTRACE_FRAME_MATRIX_SIZE=3",
                            f"-DTRACE_FRAME_PRIME={prime}",str(source_path),"-o",str(temp)],check=True)
            os.replace(temp,path)
    lib = ctypes.CDLL(str(path.resolve()))
    i = ctypes.POINTER(ctypes.c_int32)
    u = ctypes.POINTER(ctypes.c_uint64)
    v = ctypes.POINTER(ctypes.c_int64)
    lib.trace_frame_evaluate.argtypes = [ctypes.c_int]*5 + [i,u,v,ctypes.c_int,u,ctypes.POINTER(ctypes.c_ubyte),v]
    lib.trace_frame_evaluate.restype = ctypes.c_int
    lib.trace_frame_error.restype = ctypes.c_char_p
    return lib


def ptr(array, kind):
    return array.ctypes.data_as(ctypes.POINTER(kind))


def residue_row(frame, encoded, coefficients, prime, lib):
    parities,offsets,integer_fields,data,positions,_ = encoded
    fields = np.ascontiguousarray(integer_fields % prime)
    degree, = frame.degrees
    batch = 256
    multiplicity = max(batch,3*max(degree,1),comb(degree,degree//2))
    if multiplicity*(prime-1)**2 + prime >= 2**63:
        raise OverflowError("The native signed accumulator is too narrow")
    out = np.zeros(frame.ncols,dtype=np.int64)
    for start in range(0,len(coefficients),batch):
        stop = min(start+batch,len(coefficients))
        locations = positions[start:stop+1] - positions[start]
        words = data[int(positions[start]):int(positions[stop])]
        values = np.empty((stop-start,frame.ncols),dtype=np.int64)
        status = lib.trace_frame_evaluate(frame.k,frame.P,degree,prime,len(parities)-1,
                    ptr(parities,ctypes.c_int32),ptr(offsets,ctypes.c_uint64),ptr(fields,ctypes.c_int64),stop-start,
                    ptr(locations,ctypes.c_uint64),ptr(words,ctypes.c_ubyte),ptr(values,ctypes.c_int64))
        if status:
            raise ArithmeticError(lib.trace_frame_error().decode())
        weights = np.asarray([v % prime for v in coefficients[start:stop]],dtype=np.int64)
        out = (out + weights @ values) % prime
    return out.tolist()


def run(package, reference, order, target, cache, checkpoints, destination):
    frame,description,words,pin = source(package,order,target)
    encoded = arrays(frame,words)
    denominator = lcm(*(c.denominator for _,c in words))
    coefficients = [int(c*denominator) for _,c in words]
    largest = int(np.max(np.abs(encoded[2])))
    degree, = frame.degrees
    bound = (3*largest)**encoded[-1] * factorial(degree) * sum(map(abs,coefficients))
    primes = primes_for_bound(bound)
    cpp = package/"runtime/work/sp3-native.nosync/trace_frame_bmn_rank_threadsafe_v1.cpp"
    source_pin = read(package/"SOURCE_MANIFEST.json")[cpp.relative_to(package).as_posix()]
    checkpoints.mkdir(parents=True,exist_ok=True)
    vector = [0]*frame.ncols
    modulus = 1
    control = next(t for t in read(reference)["targets"] if (t["equation"],t["target"]) == (order,target))
    for p in primes:
        contract = {"source":pin,"kernel":source_pin,"fields":sha256(encoded[2].tobytes()).hexdigest(),
                    "order":order,"target":target,"prime":p,"denominator":denominator}
        path = checkpoints/f"{p}.json.gz"
        if path.exists():
            record = read(path)
            if record["inputs"] != contract:
                raise ValueError("Incompatible residue checkpoint")
            row = record["values"]
        else:
            row = residue_row(frame,encoded,coefficients,p,native(cpp,source_pin,p,cache))
            write(path,{"inputs":contract,"values":row})
        if len(row) != frame.ncols or any(not 0<=v<p for v in row):
            raise ValueError("Invalid residue vector")
        if p == PRIME:
            production = np.asarray([v*pow(denominator,-1,p)%p for v in row],dtype="<u4")
            if npy_digest(production) != control["rhs_sha256"]:
                raise ArithmeticError("The signed right-hand side differs from production")
        inv = pow(modulus,-1,p)
        vector = [v+modulus*(((r-v)*inv)%p) for v,r in zip(vector,row,strict=True)]
        modulus *= p
        print(order,target,p,frame.ncols,modulus.bit_length(),flush=True)
    numbers = [v if 2*v<=modulus else v-modulus for v in vector]
    if modulus <= 2*bound or any(abs(v)>bound for v in numbers):
        raise ArithmeticError("The modulus does not certify the exact native coordinates")
    common = gcd(denominator,*numbers)
    result = {"order":order,"target":target,"dimension":description["dimension"],"width":frame.ncols,
              "source_terms":len(words),"denominator":denominator//common,"numerators":[v//common for v in numbers],
              "production_npy_sha256":control["rhs_sha256"]}
    write(destination,result)
    return {"order":order,"target":target,"terms":len(words),"native_coordinates":frame.ncols,"exterior_degree":degree,
            "trace_length":encoded[-1],"largest_field_entry":largest,"source_denominator":denominator,
            "sum_absolute_integer_coefficients":sum(map(abs,coefficients)),
            "integer_evaluation_bound":str(bound),"CRT_primes":primes,"CRT_modulus":str(modulus),
            "coordinate_denominator":result["denominator"],"nonzero_coordinates":sum(bool(v) for v in numbers),
            "coordinate_sha256":sha256(json.dumps(result["numerators"],separators=(",",":")).encode()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("package","reference","cache","checkpoints","out","receipt"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--order",type=int,choices=(1,2),required=True)
    parser.add_argument("--target",type=int,required=True)
    a = parser.parse_args()
    result = run(a.package.resolve(),a.reference,a.order,a.target,a.cache,a.checkpoints,a.out)
    write(a.receipt,result)
