"""Fresh native formal j=24 replay. Does not infer a marked product from closure alone."""
from pathlib import Path
import hashlib
import gzip
import json
import pickle
import sys
import time

HERE = Path(__file__).resolve().parent
REPO = HERE / 'repo'
for directory in sorted({str(p.parent) for p in REPO.rglob('*.py')}):
    sys.path.append(directory)

import formal_product_correction as f
from dual633_pairing import integral
from primitive_replay import load_primitive
from trace_descent import settings

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    settings()
    before=time.monotonic()
    print('Fresh native replay starting', flush=True)
    root=REPO/'algorithms/dual_singlets_20261118/taylor_hooks/bmn_633'
    primitive,polynomial=load_primitive(root/'primitive.json.gz')
    print('Reconstructed primitive and polynomial:', len(primitive), len(polynomial), flush=True)
    with (HERE/'classical_rows.pkl').open('wb') as out:
        pickle.dump({'primitive':primitive,'polynomial':polynomial},out)
    correction,data=f.formal_correction(polynomial,HERE/'formal_fresh.json.gz')
    with (HERE/'formal_rows.pkl').open('wb') as out:
        pickle.dump({'primitive':primitive,'polynomial':polynomial,'correction':correction},out)
    record={
        'scope':'Fresh basis generation, modular nonzero rank minors with saturation, rational correction reconstruction, full formal Ward residual equality. No independent marked-product evaluation is claimed.',
        'source_commit':'9a554a6dbf1792b4f3d552cd24bf1fc6aaaee6e9',
        'prime':data['prime'],
        'formal_blocks':len(data['blocks']),
        'formal_source':sum(b['centre_nine'] for b in data['blocks']),
        'formal_incoming_rank':sum(b['incoming']['rank'] for b in data['blocks']),
        'formal_outgoing_rank':sum(b['outgoing']['rank'] for b in data['blocks']),
        'saturated_blocks':sum(b['incoming']['rank']+b['outgoing']['rank']==b['centre_nine'] for b in data['blocks']),
        'first_action_terms':data['first_action_terms'],
        'correction_terms':len(correction),
        'correction_denominator':integral(correction)[1],
        'full_formal_residual_terms':data['formal_residual_terms'],
        'fresh_archive_sha256':digest(HERE/'formal_fresh.json.gz'),
        'archived_archive_sha256':digest(root/'formal.json.gz'),
        'archive_bytes_identical':(HERE/'formal_fresh.json.gz').read_bytes()==(root/'formal.json.gz').read_bytes(),
        'decompressed_payload_identical':gzip.decompress((HERE/'formal_fresh.json.gz').read_bytes())==gzip.decompress((root/'formal.json.gz').read_bytes()),
        'archive_json_identical':json.loads(gzip.decompress((HERE/'formal_fresh.json.gz').read_bytes()))==json.loads(gzip.decompress((root/'formal.json.gz').read_bytes())),
        'decompressed_payload_sha256':hashlib.sha256(gzip.decompress((HERE/'formal_fresh.json.gz').read_bytes())).hexdigest(),
        'elapsed_seconds':time.monotonic()-before,
    }
    (HERE/'formal_fresh_receipt.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2),flush=True)

if __name__=='__main__':
    main()
