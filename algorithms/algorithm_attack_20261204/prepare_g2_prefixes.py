#!/usr/bin/env python3
"""Prepare truthful empty prefixes for a completely cold assembled G2 replay.

No source entry is computed or copied from an archived numerical minor here.
All rows must subsequently be constructed by the explicit interval workers.
"""
import argparse
import hashlib
import json
from pathlib import Path
import pickle
import resource
import time

from rebuild_g2_source_minors_derived import atomic_json, sha


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    import numpy as np
    started,cpu=time.monotonic(),time.process_time()
    sources=json.loads((args.inputs/'SOURCE_MANIFEST.json').read_text())
    for name,digest in sources.items():assert sha(args.inputs/name)==digest,name
    evidence=args.inputs/'g2_merged_product_evidence'
    hashes=json.loads((evidence/'SHA256SUMS.json').read_text())
    for name,digest in hashes.items():assert sha(evidence/name)==digest,name
    frame=json.loads((evidence/'frame_manifest.json').read_text())
    output=args.output.resolve();output.mkdir(parents=True,exist_ok=True)
    assert not list(output.iterdir()),'Use an empty prefix directory.'
    manifest=dict(scope='All prefixes are empty. No archived source entry is an input; all source rows must be independently computed by the interval workers.',
                  preparation_driver_sha256=sha(__file__),
                  source_manifest_sha256=sha(args.inputs/'SOURCE_MANIFEST.json'),spins={})
    for spin in range(1,10):
        payload=pickle.loads((evidence/('s%d.pkl'%spin)).read_bytes())
        rank=len(payload['recipes']);selected=list(map(int,payload['columns']));extra=[]
        if spin==6:
            augmented=pickle.loads((evidence/'products_s5.pkl').read_bytes())
            extra=sorted(set(map(int,augmented['columns']))-set(selected))
            assert extra==[983,984,985,2196]
        selected+=extra
        matrix_path=output/('s%d-rebuilt.npy'%spin)
        np.save(matrix_path,np.zeros((rank,len(selected)),dtype=np.int64),allow_pickle=False)
        receipt_path=output/('s%d-progress.json'%spin)
        receipt=dict(status='empty_prefix',group='G2',spin=spin,weights=frame['weights'],
                     prime=payload['prime'],rank=rank,completed_rows=0,
                     reconstructed_entries=0,supplemental_entries=0,
                     selected_columns=selected,extra_columns=extra,
                     input_sha256=hashes['s%d.pkl'%spin],code_sha256=sha(__file__),
                     backend='initialization_only_no_source_entries',
                     wall_seconds=time.monotonic()-started,cpu_seconds=time.process_time()-cpu,
                     peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     scope='The allocated array contains no reconstructed rows. Only its empty prefix is admitted to assembly.')
        atomic_json(receipt_path,receipt)
        manifest['spins'][str(spin)]=dict(completed_rows=0,receipt_sha256=sha(receipt_path),
            matrix_file_sha256=sha(matrix_path),completed_prefix_sha256=hashlib.sha256(b'').hexdigest(),
            driver_sha256=sha(__file__))
    atomic_json(output/'PREFIX_MANIFEST.json',manifest)
    print(json.dumps(dict(status='empty_prefixes_ready',source_rows_computed=0,
                          manifest_sha256=sha(output/'PREFIX_MANIFEST.json'))))


if __name__=='__main__':
    main()
