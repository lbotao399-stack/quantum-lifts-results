"""Reassemble complete circuit matrices as ordinary NPY files and check the original release."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import tempfile

import numpy as np


def check(repository, folder, cases, scratch):
    original=json.loads((repository/"data/N4_SU3_j30_independent_residuals_20261118.json").read_bytes())
    records={row["target"]:row for row in original["targets"] if row["equation"]==2}
    result=[]
    with tempfile.TemporaryDirectory(dir=scratch) as temp:
        path=Path(temp)/"matrix.npy"
        for t,kind,i in cases:
            matches=[(n,w,h) for k,s,j,n,w,h in records[t]["matrices"] if (k,s,j)==(kind,i,t)]
            if len(matches)!=1:
                raise ValueError("Unknown or ambiguous native block")
            n,w,expected=matches[0]
            base=folder/f"second-target-{t:02}"/f"{kind}-{i:02}"
            matrix=np.lib.format.open_memmap(path,mode="w+",dtype="<u4",shape=(n,w),version=(1,0))
            start=nonzero=0
            for file in sorted(base.glob("*.npy")):
                lo,hi=map(int,file.stem.split("-"))
                rows=np.load(file,allow_pickle=False)
                if (lo!=start or not lo<hi<=n or rows.shape!=(hi-lo,w)
                        or rows.dtype!=np.dtype("<u4") or np.max(rows)>=1000033):
                    raise ValueError(f"Invalid original-coordinate chunk {file.name}")
                matrix[lo:hi]=rows
                nonzero+=int(np.count_nonzero(rows))
                start=hi
            matrix.flush()
            del matrix
            with path.open("rb") as stream:
                observed=file_digest(stream,"sha256").hexdigest()
            if start!=n or observed!=expected:
                raise ArithmeticError("Reassembled matrix differs from the original calculation")
            result.append({"target":t,"kind":kind,"source":i,"rows":n,"native_coordinates":w,
                           "entries":n*w,"nonzero_entries":nonzero,"npy_sha256":observed})
            path.unlink()
    return {"prime":1000033,"matrices":result,"checked_entries":sum(r["entries"] for r in result)}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository",type=Path,required=True)
    parser.add_argument("--folder",type=Path,required=True)
    parser.add_argument("--matrix",action="append",nargs=3,default=[],metavar=("TARGET","KIND","SOURCE"))
    parser.add_argument("--target",type=int,nargs="+",default=[],help="Check every original incident matrix for each target")
    parser.add_argument("--scratch",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    cases=[(int(t),kind,int(i)) for t,kind,i in a.matrix]
    if a.target:
        original=json.loads((a.repository/"data/N4_SU3_j30_independent_residuals_20261118.json").read_bytes())
        second={r["target"]:r for r in original["targets"] if r["equation"]==2}
        if any(t not in second for t in a.target):
            parser.error("Unknown second-correction target")
        for t in a.target:
            cases.extend((t,kind,i) for kind,i,_,_,_,_ in second[t]["matrices"])
    if not cases or len(set(cases)) != len(cases):
        parser.error("Supply one or more distinct targets or matrices")
    record=check(a.repository,a.folder,cases,a.scratch)
    a.out.write_text(json.dumps(record,indent=2)+"\n")
