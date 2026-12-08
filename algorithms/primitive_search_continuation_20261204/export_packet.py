#!/usr/bin/env python3
"""Export the complete Sp4 checkpoint mathematics as portable JSON artifacts."""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path
import pickle
import shutil
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import identity_quotient as common
native=common.native


def coordinates(rows):
    return [[[int(i),str(value)] for i,value in sorted(row.items())] for row in rows]


def export(base,output):
    output.mkdir(parents=True,exist_ok=True)
    work=base/"sp4-formal"
    spaces={length:common.load(work/f"formal-Y{length}.pkl.gz") for length in (10,11,12,13)}
    words=sorted({word for data in spaces.values() for key in ("rows","images")
                  for row in data[key] for word in row})
    ids={word:i for i,word in enumerate(words)}
    formal=dict(schema="complete-native-trace-complex-v1",group="Sp(4)",
                weight=[3,3,7,0,0],field="Q",dictionary=[native.encoded(word) for word in words],
                bases={str(length):[[[ids[word],str(value)] for word,value in sorted(row.items())]
                                    for row in data["rows"]] for length,data in spaces.items()},
                images={str(length):[[[ids[word],str(value)] for word,value in sorted(row.items())]
                                     for row in data["images"]] for length,data in spaces.items()},
                lengths=[10,11,12,13],
                construction_checkpoints={str(length):native.sha256(work/f"formal-Y{length}.pkl.gz")
                                          for length in spaces})
    native.save_json(output/"complete-formal-complex.json.gz",formal)
    for length in (10,11,12):
        shutil.copyfile(work/f"formal-rank-Y{length}.json",output/f"formal-rank-Y{length}.json")
        shutil.copyfile(base/f"sp4-pfaffian-y{length}.json.gz",output/f"identities-Y{length}.json.gz")
    for name in ("independent-formal.json","independent-minors.json"):
        shutil.copyfile(work/name,output/name)
    for length in (10,11,12,13):
        shutil.copyfile(work/f"formal-Y{length}.json",output/f"formal-construction-Y{length}.json")
    packet=common.load(base/"sp4-compressed-quotient/compressed-certificate.pkl.gz")
    portable=dict(schema="complete-native-fortuitous-quotient-v1",result=packet["result"],
                  complete_kernel=coordinates(packet["complete_kernel"]),
                  complete_source_image_coordinates=coordinates(packet["complete_source_image_coordinates"]),
                  selected_kernel_indices=packet["selected_kernel_indices"],
                  source_preimage_coefficients=coordinates(packet["source_preimage_coefficients"]),
                  cycles=native.export_rows(packet["cycles"]),defects=native.export_rows(packet["defects"]),
                  identity_coordinate_duals=coordinates(packet["identity_coordinate_duals"]),
                  trace_duals=native.export_rows(packet["trace_duals"]),
                  original_input_hashes=packet["input_sha256"])
    native.save_json(output/"finite-cohomology.json.gz",portable)
    projection=common.load(base/"sp4-identity-quotient/identity-projection.pkl.gz")
    native.save_json(output/"complete-identity-projection.json.gz",dict(
        schema="complete-native-identity-projection-v1",
        residuals=native.export_rows(projection["residuals"]),
        preimage_coefficients=coordinates(projection["preimages"]),
        component_receipts=projection["component_receipts"],
        complete_target_stable_quotient_retained=True))
    for name in ("sp4-native-pfaffian-source-comparison.json","sp4-native-pfaffian-target-comparison.json"):
        shutil.copyfile(base/name,output/name)
    native_blocks=[]
    for folder,length,blocks in (("sp4-relations-middle",11,(0,1,2)),("sp4-relations",12,(0,))):
        for block in blocks:
            source=base/folder/f"relations-Y{length}-block{block}.pkl.gz"
            item=common.load(source)
            native_blocks.append(dict(length=length,block=block,skeleton=item["skeleton"],
                degree=item["degree"],source_indices=item["source_indices"],
                coefficients=coordinates(item["coefficients"]),
                polynomials=native.export_rows(item["polynomials"]),frame=item["frame"],
                proof=item["proof"],original_checkpoint_sha256=native.sha256(source)))
    native.save_json(output/"independent-native-relation-blocks.json.gz",dict(
        scope="112 exact native matrix relations used only as independent Pfaffian comparisons",
        blocks=native_blocks,remaining_native_matrix_blocks_interrupted=True))
    parent=base/"sp4-parent-transport"
    native.save_json(output/"raw-parent.json.gz",dict(result=json.loads((parent/"result.json").read_text()),
        representative=native.export_rows([common.load(parent/"parent-polynomial.pkl.gz")])[0],
        defect=native.export_rows([common.load(parent/"parent-defect.pkl.gz")])[0]))
    highest=base/"sp4-highest-parent"
    if (highest/"result.json").exists():
        native.save_json(output/"highest-parent.json.gz",dict(result=json.loads((highest/"result.json").read_text()),
            representative=native.export_rows([common.load(highest/"highest-parent.pkl.gz")])[0],
            returned_representative=native.export_rows([common.load(highest/"highest-parent-return.pkl.gz")])[0],
            returned_image=native.export_rows([common.load(highest/"highest-parent-return-image.pkl.gz")])[0]))
    factors=output/"factor-channels"
    factors.mkdir(exist_ok=True)
    for source in sorted((base/"sp4-factor-channels").glob("*.json")):
        shutil.copyfile(source,factors/source.name)
    logs=output/"development-logs"
    logs.mkdir(exist_ok=True)
    for source in sorted(base.glob("sp4*.log")):
        if "descendant" not in source.name:
            shutil.copyfile(source,logs/source.name)
    native.save_json(output/"MANIFEST.json",dict(schema="complete-sp4-research-packet-v1",
        files=[dict(path=str(p.relative_to(output)),bytes=p.stat().st_size,sha256=native.sha256(p))
               for p in sorted(output.rglob("*")) if p.is_file() and p.name!="MANIFEST.json"],
        mathematical_scope="Complete classical finite cohomology in the registered omega block and explicitly transported lower fixed-weight representatives; no primitive, quantum-lift, or score claim.",
        exporter_sha256=native.sha256(__file__)))
    print(json.dumps(dict(passed=True,output=str(output),files=len([p for p in output.rglob("*") if p.is_file()]),
                          bytes=sum(p.stat().st_size for p in output.rglob("*") if p.is_file()))),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE/"data")
    args=parser.parse_args()
    export(args.base,args.output)
