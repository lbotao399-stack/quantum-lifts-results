"""Compare every recursive control row with the independently checked pilot."""
import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
import json
import os
from pathlib import Path
from time import monotonic_ns

HERE=Path(__file__).resolve().parent


def read_rows(text,keys):
    lines=iter(text.splitlines());header=tuple(map(int,next(lines).split()))
    rows={}
    for line in lines:
        fields=line.split();key=tuple(map(int,fields[:keys]))
        row=list(map(Fraction,fields[keys:]));assert len(row)==2 and key not in rows
        rows[key]=row
    return header,rows


def determinant(rows):
    return rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE/"ten-type-control-review.json")
    args=parser.parse_args();started=monotonic_ns()
    os.sched_setaffinity(0,{min(os.sched_getaffinity(0))})
    archive=HERE/"data/scalar-pilot-0008.json.gz"
    assert sha256(archive.read_bytes()).hexdigest()=="625f6aa4bbd2e5863767044b384b46b7b90aacfaed6d8fe9a73a0f8c5666f03f"
    saved=json.loads(gzip.decompress(archive.read_bytes()))
    old_header,old_scalar=read_rows(saved["pilot-scalar.txt"],3)
    new_header,new_scalar=read_rows((args.work/"scalar.txt").read_text(),3)
    assert old_header==new_header==(2,) and set(old_scalar)==set(new_scalar)
    first=next(key for key in sorted(old_scalar) if any(old_scalar[key]))
    second=next(key for key in sorted(old_scalar) if determinant([old_scalar[first],old_scalar[key]]))
    rows=[old_scalar[first],old_scalar[second]];det=determinant(rows)
    inverse=[[rows[1][1]/det,-rows[0][1]/det],[-rows[1][0]/det,rows[0][0]/det]]
    next_rows=[new_scalar[first],new_scalar[second]]
    change=[[sum(inverse[i][k]*next_rows[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    assert determinant(change)
    def compare(old,new):
        assert set(old)==set(new)
        for key,row in old.items():
            assert [sum(row[i]*change[i][j] for i in range(2)) for j in range(2)]==new[key],key
    compare(old_scalar,new_scalar)
    old_header,old_marked=read_rows(saved["pilot-marked-1006.txt"],4)
    new_header,new_marked=read_rows((args.work/"marked.txt").read_text(),4)
    assert old_header==(2,1,60235) and new_header==(2,60235)
    compare(old_marked,new_marked)
    receipt={"passed":True,"scalar_coordinate_rows_compared":len(old_scalar),
             "marked_coordinate_rows_compared":len(old_marked),
             "exact_basis_change":[list(map(str,row)) for row in change],
             "comparison_minor_labels":[list(first),list(second)],
             "comparison_minor_determinant":str(det),
             "scalar_file_sha256":sha256((args.work/"scalar.txt").read_bytes()).hexdigest(),
             "marked_file_sha256":sha256((args.work/"marked.txt").read_bytes()).hexdigest(),
             "pilot_archive_sha256":sha256(archive.read_bytes()).hexdigest(),
             "recursive_source_sha256":sha256((HERE/"ten_type_scalar.cpp").read_bytes()).hexdigest(),
             "review_source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
             "elapsed_nanoseconds":monotonic_ns()-started,
             "scope":"Full row comparison of the new recursive construction with the independently verified complete two-copy pilot. Larger types still require their complete equations.",
             "score_credit":0}
    args.output.write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt),flush=True)


if __name__=="__main__":main()
