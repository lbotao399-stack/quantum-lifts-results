"""Build complete classical and Cartan minors in a unitary rotation highest weight."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from low_levels import save


ROOT = "algorithms/dual_singlets_20261118/taylor_hooks"
INPUTS = {"su2_cartan_kernel.cpp": "dbf93c451502ec920ff36817eda29fe6284965e75b37bf1d8097f16fb3a017af",
          "unitary_parity.cpp": "b84e5afc7d3164867917d37c653bd425487c45eeec2c743bdbcc3316d9c1185c",
          "native/sha256.json": "e9b4b27cc87fc4970ea43b65db417227695c90c9569a8d065f7c660bfec8f525"}


def native_inputs(repository):
    root = repository/ROOT
    if sha256((root/"native/sha256.json").read_bytes()).hexdigest() != INPUTS["native/sha256.json"]:
        raise ValueError("The native source manifest differs")
    hashes = json.loads((root/"native/sha256.json").read_bytes())
    pins = {**INPUTS, **{"native/"+key: pin for key,pin in hashes.items()}}
    if any(sha256((root/key).read_bytes()).hexdigest() != pin for key,pin in pins.items()):
        raise ValueError("The native integral action or frame construction differs")
    return root, pins


def seed_for(colours, prime, member):
    return int.from_bytes(sha256(f"{colours}/{prime}/{member}".encode()).digest()[:4], "big")+1


def calculate(repository, colours, weights, prime, scratch, output, through_length=None):
    root, pins = native_inputs(repository)
    weights = sorted(tuple(w) for w in weights)
    if (not weights or len(set(weights)) != len(weights)
            or any(len(w) != 5 or min(w) < 0 or not sum(w)
                   or w[0] < w[1] or w[2] < w[3] or w[3] < w[4] for w in weights)):
        raise ValueError("Expected distinct dominant dotted-first weights")
    scratch.mkdir(parents=True, exist_ok=True)
    experiment = dict(colours=colours, prime=prime, weights=weights, source_sha256=pins)
    if through_length is not None:
        if not 1 <= through_length <= min(map(sum, weights)):
            raise ValueError("The final length must belong to every selected weight")
        experiment["through_length"] = through_length
    temporary = output.with_suffix(".writing")
    with TemporaryDirectory() as build, ZipFile(temporary, "w") as archive:
        binary = Path(build)/"cartan_kernel"
        subprocess.run(["c++", "-O3", "-std=c++17", "-I", str(root/"native"),
                        str(root/"su2_cartan_kernel.cpp"), "-o", str(binary)], check=True)
        for w in weights:
            tag = "-".join(map(str, w))
            for y in range(1, (through_length or sum(w))+1):
                member = f"{tag}/{y}.json"
                seed = seed_for(colours,prime,member)
                checkpoint = scratch/f"su{colours}-{prime}-{tag}-{y}.json"
                if checkpoint.is_file():
                    record = json.loads(checkpoint.read_bytes())
                else:
                    # The imported character engine takes the three flavour labels first.
                    args = [*w[2:], *w[:2], y, prime, seed, f"SU{colours}"]
                    record = json.loads(subprocess.check_output([str(binary), *map(str,args)],
                                        env={**os.environ, "PAR_THREADS": "1"}))
                    pending = checkpoint.with_suffix(".writing")
                    pending.write_text(json.dumps(record,separators=(",",":"))+"\n")
                    pending.replace(checkpoint)
                if ((record["mode"],record["gauge"],record["prime"],record["seed"],record["length"])
                        != ("classical_Cartan_kernel", f"SU{colours}",prime,seed,y)
                        or record["sector"] != list(w[2:]+w[:2]) or record["j"] != 2*sum(w)+sum(w[:2])):
                    raise ValueError("A stored minor belongs to a different native run")
                save(archive, member, record)
                if record["cochains"]:
                    ranks = [record[k]["rank"] for k in ("incoming","outgoing","outgoing_and_Cartan")]
                    print(colours,w,y,record["cochains"],*ranks,flush=True)
        save(archive,"scope.json",experiment)
    temporary.replace(output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",type=Path,required=True)
    p.add_argument("--colours",type=int,choices=(3,4),required=True)
    p.add_argument("--weight",action="append",nargs=5,type=int,required=True)
    p.add_argument("--prime",type=int,choices=(1000003,1000033),required=True)
    p.add_argument("--scratch",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--through-length",type=int,help="Stop after this length in each selected weight")
    a=p.parse_args()
    calculate(a.repository.resolve(),a.colours,a.weight,a.prime,a.scratch,a.out,a.through_length)
