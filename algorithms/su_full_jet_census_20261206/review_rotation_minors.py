"""Check highest-weight minors against ordinary characters and a fresh native kernel solve."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from bmn_taylor_descendants import weyl_shifts
from polarized_cochains import rotation_dimensions
from rotation_minors import native_inputs, seed_for
from schur_census import characters


def checked_minor(record, rows, columns, prime):
    rank = record["rank"]
    for key, limit in (("rows", rows), ("columns", columns)):
        selected = record[key]
        if len(selected) != rank or len(set(selected)) != rank or any(i < 0 or i >= limit for i in selected):
            raise ValueError("Invalid minor indices")
    if not 0 < record["det"] < prime or (rank == 0 and record["det"] != 1):
        raise ValueError("Invalid minor determinant")
    return rank


def highest_dimensions(ordinary, weight):
    dimensions = Counter()
    for shift, sign in weyl_shifts():
        other = tuple(i+k for i,k in zip(weight,shift,strict=True))
        if min(other) >= 0:
            for (length, _), (_, finite) in ordinary[other].items():
                dimensions[length] += sign*finite
    if set(dimensions) != set(range(sum(weight)+1)) or min(dimensions.values()) < 0:
        raise ValueError("Incomplete ordinary cochain character")
    return dimensions


def review(repository, data, packet, through_length=None):
    root, pins = native_inputs(repository)
    with ZipFile(packet) as archive, TemporaryDirectory() as build:
        scope = json.loads(archive.read("scope.json"))
        n, prime = scope["colours"], scope["prime"]
        weights = [tuple(w) for w in scope["weights"]]
        if (scope["source_sha256"] != pins or n not in (3,4) or prime not in (1000003,1000033)
                or not weights or weights != sorted(set(weights))):
            raise ValueError("Unexpected native certificate scope")
        if (scope.get("through_length") != through_length or
                through_length is not None and not 1 <= through_length <= min(map(sum, weights))):
            raise ValueError("The requested length range differs from the archive")
        other_prime = 1000033 if prime == 1000003 else 1000003
        cochains = data/f"su{n}-cochains.csv.gz"
        ordinary = characters(cochains,max(map(sum,weights)))
        binary = Path(build)/"chain"
        subprocess.run(["c++","-std=c++17","-O3",str(root/"native/engine.cpp"),"-o",str(binary)], check=True)
        environment = {**os.environ,"A_MARGIN":"3","A_CHECK":"1","A_VERB":"0","A_SCALAR":"0","PAR_THREADS":"1"}
        environment.pop("A_NORHO",None)
        members = ["scope.json"]
        results = []
        for w in weights:
            tag = "-".join(map(str,w))
            q = sum(w)
            last = q if through_length is None else through_length
            seed = seed_for(n,other_prime,tag+"/chain")
            native_weight = [*w[2:],*w[:2]]
            args = ["chain",f"SU{n}",*native_weight,1,last,seed,other_prime]
            check = json.loads(subprocess.check_output([str(binary),*map(str,args)],env=environment))
            if (check["mode"] != "chain" or check["gauge"] != f"SU{n}" or check["sector"] != native_weight
                    or check["prime"] != other_prime or check["seed"] != seed or check["j"] != 2*q+sum(w[:2])
                    or [b["Y"] for b in check["blocks"]] != list(range(1,last+1))):
                raise ValueError("The independent chain covers a different sector")
            dimensions = (highest_dimensions(ordinary, w) if w in ordinary
                          else rotation_dimensions(repository, n, w))
            if dimensions[0]:
                raise ArithmeticError("A positive weight cannot contain the unit")
            checked = []
            previous_out = 0
            for b in check["blocks"]:
                y = b["Y"]
                member = f"{tag}/{y}.json"
                members.append(member)
                r = json.loads(archive.read(member))
                dim = dimensions[y]
                if (r["mode"] != "classical_Cartan_kernel" or r["gauge"] != check["gauge"]
                        or r["prime"] != prime or r["seed"] != seed_for(n,prime,member)
                        or r["sector"] != native_weight or r["length"] != y or r["j"] != check["j"]
                        or r["cochains"] != dim or b["dim"] != dim):
                    raise ValueError("The integral highest-weight frames disagree with the ordinary character")
                incoming = outgoing = joint = 0
                if dim:
                    if (r["parent"] != dimensions[y-1] or r["next"] != dimensions[y+1]
                            or r["stacked_rows"] < r["next"]):
                        raise ValueError("Wrong dimensions of the adjacent maps")
                    incoming = checked_minor(r["incoming"],dim,r["parent"],prime)
                    outgoing = checked_minor(r["outgoing"],r["next"],dim,prime)
                    joint = checked_minor(r["outgoing_and_Cartan"],r["stacked_rows"],dim,prime)
                upper = dim-incoming-outgoing
                kernel_upper = dim-incoming-joint
                if (incoming != previous_out or joint < outgoing or kernel_upper < 0
                        or [incoming,outgoing,upper,upper-kernel_upper] !=
                           [b["rank_in"],b["rank_out"],b["h"],b.get("rho",0)]):
                    raise ArithmeticError(("Fresh nullspace and diagonal restriction disagree",w,y))
                checked.append(dict(length=y,cochains=dim,incoming=incoming,outgoing=outgoing,
                                    joint=joint,kernel_upper=kernel_upper))
                previous_out = outgoing
            results.append(dict(weight=w,second_seed=seed,lengths=checked))
            print(f"SU{n} {w} checked at both primes",flush=True)
        if sorted(members) != sorted(archive.namelist()):
            raise ValueError("Missing or duplicate highest-weight certificate members")
    receipt = dict(colours=n,minor_prime=prime,check_prime=other_prime,
                   archive_sha256=sha256(packet.read_bytes()).hexdigest(),
                   cochains_sha256=sha256(cochains.read_bytes()).hexdigest(),weights=results)
    if through_length is not None:
        receipt["through_length"] = through_length
    return receipt


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--through-length",type=int,help="Check exactly the stated prefix of an archived chain")
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--out",type=Path)
    mode.add_argument("--verify",type=Path)
    a = p.parse_args()
    payload = (json.dumps(review(a.repository.resolve(),a.data,a.archive,a.through_length),indent=2)+"\n").encode()
    if a.out:
        a.out.write_bytes(payload)
    elif a.verify.read_bytes() != payload:
        raise ArithmeticError("The highest-weight replay differs")
