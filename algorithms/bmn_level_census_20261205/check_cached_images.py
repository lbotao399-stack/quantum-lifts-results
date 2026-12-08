"""Check eviction, interruption, and reconstruction against an exact two-flavour boundary."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile

from compressed_images import setup
from first_spin import highest_column
from paired_sources import discover_bordered, review


def check(repository, libraries, data):
    group, weight = "G2", (13,2,0)
    with ZipFile(data/(group+".zip")) as z:
        column = highest_column(json.loads(z.read("characters.json")), group, weight)
    target = column["blocks"][2]["dimension"]
    args = (group,column,2,target,1000,8,setup(repository),libraries)
    original = discover_bordered(*args)
    checkpoints = []
    def remember(record):
        if not checkpoints and 0 < record["rank_lower"] < target:
            checkpoints.append(record)
    cached = discover_bordered(*args,cache_bytes=64,checkpoint=remember)
    if cached != original or cached["rank_lower"] != target or not checkpoints:
        raise ArithmeticError("The bounded cache must reproduce the complete uncached packet")
    first, = checkpoints
    resumed = discover_bordered(*args,prior=first,cache_bytes=4096)
    for packet in (original,resumed):
        receipt = review(repository,libraries,packet)
        if receipt["outgoing_lower"] != target or not receipt["determinant"]:
            raise ArithmeticError("The reconstructed native minor misses the full rational rank")
    try:
        discover_bordered(*args,prior=dict(first,evaluation_sha256="0"*64),cache_bytes=64)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError("A corrupted checkpoint passed reconstruction")
    return dict(group=group,weight=list(weight),rank=target,checkpoint_rank=first["rank_lower"],
                native_determinant=original["determinant"],resumed_determinant=resumed["determinant"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repository",required=True,type=Path)
    p.add_argument("--libraries",required=True,type=Path)
    p.add_argument("--data",default=Path(__file__).resolve().parent/"data",type=Path)
    a=p.parse_args()
    print(json.dumps(check(a.repository.resolve(),a.libraries.resolve(),a.data.resolve())))
