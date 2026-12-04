#!/usr/bin/env python3
"""Run all native frames in a separate process from the exact formal ranks.

The input is the three freshly generated complete formal bases, authenticated
before and after use.  This command reads no archived target certificate.
"""
import argparse
from pathlib import Path
from construct_omega import Run,load,decode,output,native,ROOT

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--formal-workdir',type=Path,required=True)
p.add_argument('--workdir',type=Path,required=True)
a=p.parse_args()
run=Run(a.workdir)
inputs={str(i):{'path':str((a.formal_workdir/f'formal_length{i}.json.gz').resolve()),
                'sha256':native.sha256(a.formal_workdir/f'formal_length{i}.json.gz')} for i in (10,11,12)}
output(a.workdir/'frame_source_inputs.json',{'fresh_formal_basis_inputs':inputs,
    'driver_sha256':native.sha256(Path(__file__)),'no_archived_target_inputs':True})
formal={i:decode(load(a.formal_workdir/f'formal_length{i}.json.gz')['basis']) for i in (10,11,12)}
run.frames(formal)
assert all(native.sha256(Path(v['path']))==v['sha256'] for v in inputs.values())
run.log('all_complete_native_frames_and_identities_finished',input_hashes_unchanged=True)
