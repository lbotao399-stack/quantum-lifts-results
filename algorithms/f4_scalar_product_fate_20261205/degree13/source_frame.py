"""Assemble the complete 999-dimensional native degree-thirteen source frame."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat


def pack(paths, folder):
    seeds, rows, recipes = None, [], []
    for path in paths:
        packet=json.loads(gzip.decompress(path.read_bytes()))
        if seeds is None:
            seeds=packet["point_seeds"]
        if (packet["shape"] != [4,3,3,3] or packet["prime"] != 1009 or
                packet["point_seeds"] != seeds or packet.get("previous_rank",0) != len(recipes)):
            raise ValueError("Source banks do not share the same native frame")
        rows.extend(packet["rows"])
        if len(recipes)==0:
            recipes.extend({"width":0,"traces":r} for r in packet["recipes"])
        else:
            recipes.extend(packet["recipes"])
        if len(recipes)!=len(rows) or len(recipes)!=packet["rank"]:
            raise ValueError("Source record lengths disagree")
    if len(rows)!=999:
        raise ArithmeticError("The source frame does not reach the independent character")
    columns=packet["selected_columns"]
    square=np.array(rows,dtype=np.uint16)[:,columns]
    determinant=int(nmod_mat(square.tolist(),1009).det())
    if determinant!=packet["determinant"] or not determinant:
        raise ArithmeticError("The assembled native source determinant failed")
    raw=square.astype("<u2").tobytes()
    record={"shape":[4,3,3,3],"prime":1009,"point_seeds":seeds,"recipes":recipes,
            "columns":columns,"source_minor_sha256":sha256(raw).hexdigest(),"determinant":determinant}
    folder.mkdir(exist_ok=True)
    (folder/"source-basis.json.gz").write_bytes(gzip.compress(json.dumps(record,separators=(",",":")).encode(),mtime=0))
    (folder/"source-minor.u16.gz").write_bytes(gzip.compress(raw,mtime=0))
    print(f"{len(rows)} native sources, determinant {determinant}, {len(raw)} uncompressed bytes")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet",type=Path,action="append",required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    pack(args.packet,args.out)
