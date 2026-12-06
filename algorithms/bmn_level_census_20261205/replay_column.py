"""Rebuild a compressed ordinary-weight certificate from the group, charge and probe settings."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile


def replay(repository, libraries, archive_path, folder, spins=None):
    here=Path(__file__).resolve().parent
    folder.mkdir(parents=True,exist_ok=True)
    with ZipFile(archive_path) as archive:
        column=json.loads(archive.read("column.json"))
        group,weight=column["group"],column["weight"]
        allowed=list(range(2,len(column["dimensions"])))
        requested=allowed if spins is None else sorted(set(spins))
        if not requested or not set(requested)<=set(allowed):
            raise ValueError("The requested source spin is outside this certificate")
        charfile=folder/"characters.json"
        with ZipFile(here/"data"/(group+".zip")) as source:
            charfile.write_bytes(source.read("characters.json"))
        common=["--repository",str(repository),"--libraries",str(libraries)]
        for spin in requested:
            name=f"{spin}.json"
            review_name=f"{spin}-review.json"
            config=json.loads(archive.read(name))
            args=["--characters",str(charfile),"--weight",*map(str,weight),"--spin",str(spin),
                  "--width",str(config["width"]),"--prime",str(config["prime"]),"--seed",str(config["seed"])]
            if "source_factor" in config:
                args.extend(["--source-factor",str(config["source_factor"])])
            if config.get("layout")=="cyclic":
                args.append("--cyclic")
            subprocess.run([sys.executable,"-B",str(here/"compressed_images.py"),*common,*args,
                            "--out",str(folder/name)],check=True)
            subprocess.run([sys.executable,"-B",str(here/"review_compressed.py"),*common,
                            "--packet",str(folder/name),"--out",str(folder/review_name)],check=True)
            for member in (name,review_name):
                if (folder/member).read_bytes()!=archive.read(member):
                    raise ArithmeticError(("Published and regenerated packets differ",member))
        if requested==allowed:
            counts={p["points"] for p in column["products"]}
            if len(counts)!=1:
                raise ValueError("Inconsistent Cartan point count")
            subprocess.run([sys.executable,"-B",str(here/"compact_column.py"),"--repository",str(repository),
                            "--boundaries",str(folder),"--group",group,"--weight",*map(str,weight),
                            "--points",str(counts.pop()),"--out",str(folder/"column.json")],check=True)
            if (folder/"column.json").read_bytes()!=archive.read("column.json"):
                raise ArithmeticError("The independently verified column differs")
    print(group,weight,"reproduced source spins",requested)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("repository","libraries","archive","scratch"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--spin",type=int,action="append")
    a=parser.parse_args()
    replay(a.repository.resolve(),a.libraries.resolve(),a.archive,a.scratch.resolve(),a.spin)
