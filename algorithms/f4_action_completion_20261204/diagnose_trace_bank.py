"""Diagnose completed registered trace-bank data; generate no new samples."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
import json
import resource
from time import process_time, perf_counter

import numpy as np
from flint import nmod_mat

HERE = Path(__file__).resolve().parent


def rank(array, prime):
    values = np.ascontiguousarray(array, dtype=np.uint16)
    assert not np.any(values == 65535)
    return int(nmod_mat(values.shape[0], values.shape[1],
                        memoryview(values.ravel()), prime).rank())


def main():
    cpu, wall = process_time(), perf_counter()
    original = json.loads((HERE/'middle-frame/receipt.json').read_text())
    bank = json.loads((HERE/'middle-frame/recipes.json').read_text())
    second = json.loads((HERE/'connected-frame/receipt.json').read_text())
    assert original['completed_candidates_by_point'] == [8192]*24
    assert any(row['points'] == 16 and row['new_candidates'] == 4096
               for row in second['rank_checks'])
    first_values = np.memmap(HERE/'middle-frame/gradients.u16', dtype='<u2',
                             mode='r', shape=(24,8192,312))
    connected = np.memmap(HERE/'connected-frame/gradients.u16', dtype='<u2',
                          mode='r', shape=(24,8192,312))
    stable_slice = np.ascontiguousarray(connected[:16,:4096])
    connected_rank = rank(stable_slice.transpose(0,2,1).reshape(4992,4096),1009)
    result = dict(schema='f4-existing-trace-bank-diagnosis-v1',
        source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        complete_C04=False, points_claimed=0, new_candidate_evaluations=0,
        original_receipt_sha256=sha256((HERE/'middle-frame/receipt.json').read_bytes()).hexdigest(),
        connected_completed_slice_shape=[16,4096,312],
        connected_completed_slice_sha256=sha256(stable_slice.tobytes()).hexdigest(),
        connected_sampled_rank=connected_rank,
        combined_sampled_rank=next(row['rank'] for row in second['rank_checks']
                                  if row['points']==16 and row['new_candidates']==4096),
        groups=[])
    print(json.dumps({key:value for key,value in result.items() if key!='groups'}),flush=True)
    groups=defaultdict(list)
    for index, item in enumerate(bank):
        sizes=tuple(sorted(map(len,item['traces'])))
        marked=next(len(word) for word in item['traces'] if any(len(token)==2 for token in word))
        groups[sizes,marked].append(index)
    for (sizes,marked), columns in sorted(groups.items()):
        values=np.ascontiguousarray(first_values[:,columns]).transpose(0,2,1).reshape(7488,len(columns))
        record=dict(trace_lengths=sizes,marked_trace_length=marked,candidates=len(columns),
                    sampled_rank=rank(values,1009))
        result['groups'].append(record)
        print(json.dumps(record),flush=True)
    result.update(cpu_seconds=process_time()-cpu,elapsed_seconds=perf_counter()-wall,
                  peak_resident_memory_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
                  scope='Diagnostics of frozen sampled polynomials only; sampled ranks are lower bounds, not invariant-space or bank-span upper bounds.')
    (HERE/'trace-bank-diagnosis.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
