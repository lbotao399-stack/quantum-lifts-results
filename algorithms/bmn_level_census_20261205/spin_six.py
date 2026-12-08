"""Assemble and reproduce the independently verified level-30 spin-six highest weights."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile


def checked_rows(archive, group, characters, seven):
    highest = {tuple(c["weight"]): c for c in characters["columns"]}
    if characters["group"] != group or characters["level"] != 30:
        raise ValueError("The character table has the wrong scope")
    names = archive.namelist()
    if (len(names) != len(set(names)) or any(n.split("/",1)[0] not in {"G2","Sp3"} for n in names)
            or any(not n.endswith(("/boundary.json", "/review.json")) for n in names)):
        raise ValueError("Invalid spin-six archive inventory")
    packets = {n.rsplit("/",1)[0] for n in names if n.startswith(group+"/")}
    result = {}
    for path in sorted(packets):
        packet, review = (json.loads(archive.read(path+"/"+n)) for n in ("boundary.json","review.json"))
        w = tuple(packet["highest_weight"])
        if (w not in highest or path != group+"/"+ "-".join(map(str,w)) or w in result
                or any(packet[k] != review[k] for k in ("group","highest_weight","spin","prime","determinant"))
                or (packet["group"],packet["level"],packet["spin"],packet["prime"]) != (group,30,6,251)):
            raise ValueError("Mismatched spin-six highest weight or field")
        dims = {b["spin"]: b["dimension"] for b in highest[w]["blocks"]}
        incoming = 0
        for s in range(max(dims),6,-1):
            incoming = dims[s] - incoming - (seven[w] if s == 7 else 0)
            if incoming < 0:
                raise ArithmeticError("The upper-spin character is inconsistent")
        d, out = dims[6], len(packet["witnesses"])
        columns = packet["evaluation_columns"]
        if (not 0 < packet["determinant"] < 251 or not 0 < out == packet["rank_lower"] == review["outgoing_lower"]
                or len(columns) != out or len(set(columns)) != out
                or any(not 0 <= c < packet["width"] for c in columns)
                or review["dimension"] != d or review["incoming"] != incoming
                or review["root_equations"] != (4 if w == (5,5,5) else 2)*out
                or review["nilpotence_checks"] != out or review["joint_coordinates"] != out*packet["width"]
                or not review["literal_trace_values"] or not review["numpy_controls"]
                or d-incoming-out != review["cohomology_upper"] or review["cohomology_upper"] != 0):
            raise ArithmeticError(("The spin-six component is not saturated",group,w))
        result[w] = review
    return result


def replay(repository,libraries,data,group,weight,folder):
    here=Path(__file__).resolve().parent
    path=group+"/"+"-".join(map(str,weight))+"/"
    folder.mkdir(parents=True,exist_ok=True)
    with ZipFile(data/"spin-six.zip") as archive:
        packet=json.loads(archive.read(path+"boundary.json"))
        common=[sys.executable,"-B",str(here/"singlet_images.py")]
        paths=["--repository",str(repository),"--libraries",str(libraries),"--data",str(data)]
        opts=["--group",group,"--spin","6","--width",str(packet["width"]),"--seed",str(packet["seed"])]
        if packet.get("construction")=="highest_tensor_product":
            opts.extend(["--weight",*map(str,weight)])
        if "source_factor" in packet:
            opts.extend(["--source-factor",str(packet["source_factor"])])
        if packet.get("shared_traces"):
            opts.append("--shared-traces")
        subprocess.run([*common,"run",*paths,*opts,"--out",str(folder/"boundary.json")],check=True)
        review_flags = ["--shared-traces"] if json.loads(archive.read(path+"review.json")).get("shared_trace_review") else []
        subprocess.run([*common,"review",*paths,*review_flags,"--packet",str(folder/"boundary.json"),
                        "--out",str(folder/"review.json")],check=True)
        for n in ("boundary.json","review.json"):
            if (folder/n).read_bytes()!=archive.read(path+n):
                raise ArithmeticError(("Spin-six replay differs",path+n))
    print(group,weight,"matched construction, integral variation and determinant")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","scratch"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    p.add_argument("--group",choices=("G2","Sp3"),required=True)
    p.add_argument("--weight",type=int,nargs=3,required=True)
    a=p.parse_args()
    replay(a.repository.resolve(),a.libraries.resolve(),a.data.resolve(),a.group,a.weight,a.scratch.resolve())
