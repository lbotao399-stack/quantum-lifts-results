"""Check the published scalar and predecessor minors in their original coordinates."""
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from flint import nmod_mat

HERE=Path(__file__).resolve().parent


def run():
    def load(name):
        return json.loads(gzip.decompress((HERE/name).read_bytes()))
    source=load("data/source-basis.json.gz")
    raw=gzip.decompress((HERE/"data/source-minor.u16.gz").read_bytes())
    cols=source["columns"]
    if (len(source["recipes"])!=999 or len(set(cols))!=999 or len(cols)!=999 or
            min(cols)<0 or max(cols)>=312*len(source["point_seeds"]) or
            sha256(raw).hexdigest()!=source["source_minor_sha256"]):
        raise ArithmeticError("Invalid original source frame")
    m=np.frombuffer(raw,dtype="<u2").reshape(999,999)
    det=int(nmod_mat(m.tolist(),1009).det())
    if not det or det!=source["determinant"]:
        raise ArithmeticError("The original source determinant failed")
    targets=load("scalar-frame.json.gz")
    rows=targets["rows"]
    i=targets["actual_shapes"].index([4,3,3,3])
    counts={}
    for name,bank in (("boundary_minor",rows),("augmented_minor",rows+[targets["actual_rows"][i]])):
        record=targets[name]
        selected=record["columns"]
        matrix=np.array(bank)[:,selected]
        value=int(nmod_mat(matrix.tolist(),1009).det())
        if not value or record["rank"]!=len(bank) or record["determinant"]!=value:
            raise ArithmeticError("The scalar target minor failed")
        counts[name]=[len(bank),value]
    return {"predecessor_minor":[999,det],**counts}


if __name__=="__main__":
    print(json.dumps(run()))
