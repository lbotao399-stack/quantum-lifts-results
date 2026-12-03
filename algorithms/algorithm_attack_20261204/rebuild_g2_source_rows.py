#!/usr/bin/env python3
"""Reconstruct one explicit, disjoint G2 source-row interval.

This scheduling variant uses the same checked literal Q0 factors and cached
half-trace kernel as rebuild_g2_source_minors_derived.py. It never claims that
a partial interval is a complete source minor. The assembler verifies exact
gap-free row coverage before producing the complete reconstruction receipt.
"""
import argparse
from collections import OrderedDict
import hashlib
import json
import math
from pathlib import Path
import pickle
import resource
import sys
import time

from rebuild_g2_source_minors_derived import atomic_json, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--spin', type=int, required=True)
    parser.add_argument('--start', type=int, required=True)
    parser.add_argument('--stop', type=int, required=True)
    parser.add_argument('--library', type=Path, required=True)
    parser.add_argument('--controls', type=Path, required=True)
    parser.add_argument('--cache-mib', type=int, default=64)
    parser.add_argument('--term-chunk', type=int, default=4096)
    args = parser.parse_args()
    root, output = args.inputs.resolve(), args.output.resolve()
    started, started_cpu = time.monotonic(), time.process_time()
    controls = json.loads(args.controls.read_text())
    assert controls['status'] == 'all_derived_matrix_and_independent_symbolic_Q0_controls_passed'
    assert controls['library_sha256'] == sha(args.library)
    code_dir = Path(__file__).resolve().parent
    for key, name in [('kernel_sha256', 'trace_values_derived.cpp'),
                      ('bridge_sha256', 'derived_trace_backend.py'),
                      ('derived_Q0_sha256', 'derived_q0.py')]:
        assert controls[key] == sha(code_dir/name)
    manifest_sources = json.loads((root/'SOURCE_MANIFEST.json').read_text())
    for name, digest in manifest_sources.items():
        assert sha(root/name) == digest, name
    sys.path.insert(0, str(root/'runtime/work/sp3-native.nosync'))
    import numpy as np
    import g2_bmn_complex_v1 as base
    import derived_q0
    from derived_trace_backend import DerivedTraceBackend
    backend = DerivedTraceBackend(args.library)
    evidence = root/'g2_merged_product_evidence'
    hashes = json.loads((evidence/'SHA256SUMS.json').read_text())
    for name in ['frame_manifest.json', 's%d.pkl'%args.spin]:
        assert sha(evidence/name) == hashes[name]
    manifest = json.loads((evidence/'frame_manifest.json').read_text())
    payload = pickle.loads((evidence/('s%d.pkl'%args.spin)).read_bytes())
    prime = payload['prime']
    rank = len(payload['recipes'])
    assert prime == manifest['prime'] == 1000003
    assert 0 <= args.start < args.stop <= rank
    selected = list(map(int, payload['columns']))
    extra = []
    if args.spin == 6:
        assert sha(evidence/'products_s5.pkl') == hashes['products_s5.pkl']
        augmented = pickle.loads((evidence/'products_s5.pkl').read_bytes())
        extra = sorted(set(map(int, augmented['columns']))-set(selected))
        assert extra == [983, 984, 985, 2196]
    selected += extra
    cache_bytes = args.cache_mib*1024**2
    assert cache_bytes >= 0 and args.term_chunk >= 1

    class CachedFrame(base.native.Frame):
        def __init__(self, *values, **options):
            super().__init__(*values, **options)
            self.cache = OrderedDict()
            self.cache_size = 0

        def necklace_values(self, necklaces):
            words = sorted(set(necklaces))
            missing = [word for word in words if word not in self.cache]
            # Retain requested entries before an insertion can evict them.
            answer = {word:self.cache[word] for word in words if word in self.cache}
            answer.update(backend.evaluate(self, missing) if missing else {})
            for word in words:
                if word in self.cache:
                    self.cache.move_to_end(word)
                    continue
                value, degree = answer[word]
                value = np.ascontiguousarray(value, dtype=np.int64)
                answer[word] = (value, degree)
                if value.nbytes <= cache_bytes:
                    while self.cache and self.cache_size+value.nbytes > cache_bytes:
                        _, old = self.cache.popitem(last=False)
                        self.cache_size -= old[0].nbytes
                    self.cache[word] = (value, degree)
                    self.cache_size += value.nbytes
            return answer

    frames, restrictions = [], []
    offset = 0
    for degree, meta in sorted(manifest['frames'][str(args.spin-1)].items(), key=lambda x:int(x[0])):
        degree = int(degree)
        positions = [i for i, column in enumerate(selected) if offset <= column < offset+meta['columns']]
        original = [selected[i]-offset for i in positions]
        offset += meta['columns']
        if not positions:
            continue
        frame = CachedFrame(degree, meta['points'], meta['seed'], prime, k=meta['k'])
        assert frame.ncols == meta['columns']
        ncomp = math.comb(meta['k'], degree)
        points = sorted({column//ncomp for column in original})
        indices = {point:i for i, point in enumerate(points)}
        local = [indices[column//ncomp]*ncomp+column%ncomp for column in original]
        frame.L = {letter:(odd,np.ascontiguousarray(value[points]))
                   for letter,(odd,value) in frame.L.items()}
        frame.P, frame.ncols = len(points), len(points)*frame.cpp
        derived_q0.add_derived_letters(frame)
        frames.append((degree, frame, positions, local))
        restrictions.append(dict(degree=degree,original_points=meta['points'],evaluated_points=points,
                                 output_positions=positions,local_columns=local))

    output.mkdir(parents=True, exist_ok=True)
    prefix = 's%d-rows-%d-%d'%(args.spin,args.start,args.stop)
    matrix_path, receipt_path = output/(prefix+'.npy'), output/(prefix+'.json')
    assert not matrix_path.exists() and not receipt_path.exists(), 'Use a fresh interval output.'
    matrix = np.lib.format.open_memmap(matrix_path,mode='w+',dtype=np.int64,
                                     shape=(args.stop-args.start,len(selected)))
    completed = 0

    def report():
        receipt = dict(status='complete_range' if completed==args.stop-args.start else 'running_range',
            group='G2',spin=args.spin,prime=prime,weights=manifest['weights'],rank=rank,
            first_row=args.start,stop_row=args.stop,completed_interval_rows=completed,
            next_row=args.start+completed,selected_columns=selected,extra_columns=extra,
            reconstructed_entries=completed*rank,supplemental_entries=completed*len(extra),
            input_sha256=hashes['s%d.pkl'%args.spin],code_sha256=sha(__file__),
            whole_spin_driver_sha256=sha(code_dir/'rebuild_g2_source_minors_derived.py'),
            source_manifest_sha256=sha(root/'SOURCE_MANIFEST.json'),
            trace_backend_controls_sha256=sha(args.controls),
            backend='literal_Q0_matrix_factors_with_independent_cached_half_traces',
            backend_sources={name:sha(code_dir/name) for name in
                             ('derived_trace_backend.py','trace_values_derived.cpp','derived_q0.py')},
            compiled_library_sha256=sha(args.library),frame_restrictions=restrictions,
            maximum_terms_per_evaluation=args.term_chunk,dense_word_value_budget_bytes=32*1024**2,
            wall_seconds=time.monotonic()-started,cpu_seconds=time.process_time()-started_cpu,
            peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            matrix_file=matrix_path.name,
            scope='Only the explicitly stated half-open row interval is reconstructed. Every selected coordinate is independently evaluated; archived entries are comparison targets only. No full-minor or performance claim is made here.')
        if completed==args.stop-args.start:
            receipt['reconstructed_matrix_sha256'] = hashlib.sha256(np.ascontiguousarray(matrix).tobytes()).hexdigest()
        atomic_json(receipt_path,receipt)
        print(json.dumps({key:receipt[key] for key in ('status','spin','first_row','stop_row','completed_interval_rows','wall_seconds','peak_rss_kib')}),flush=True)

    for source_index in range(args.start,args.stop):
        expression = base.hw_extremal.project({payload['recipes'][source_index]:1},
                                            (args.spin,)+tuple(manifest['weights']),prime)
        image = derived_q0.action(expression,prime)
        image = {word:int(coefficient)%prime for word,coefficient in image.items() if coefficient%prime}
        values = np.zeros((1,len(selected)),dtype=np.int64)
        for degree,frame,positions,local in frames:
            # Evaluation is linear over the same prime field. Bound the dense
            # term-by-coordinate matrix rather than materializing an entire
            # large projected row. Each addition is reduced immediately, so
            # its integer sum is below 2*prime and cannot overflow int64.
            chunk_size=max(1,min(args.term_chunk,(32*1024**2)//(8*frame.ncols)))
            part={}
            for word,coefficient in image.items():
                if derived_q0.degree(word)!=degree:
                    continue
                part[word]=coefficient
                if len(part)==chunk_size:
                    values[:,positions]=(values[:,positions]+base.original_evaluate([part],frame)[:,local])%prime
                    part={}
            if part:
                values[:,positions]=(values[:,positions]+base.original_evaluate([part],frame)[:,local])%prime
        assert np.array_equal(values[0,:rank],payload['minor'][source_index]), (args.spin,source_index)
        if extra:
            row_index = {int(row):i for i,row in enumerate(augmented['rows']) if row<rank}
            column_index = {int(column):i for i,column in enumerate(augmented['columns'])}
            expected = augmented['minor'][row_index[source_index],[column_index[column] for column in extra]]
            assert np.array_equal(values[0,rank:],expected), ('supplemental',args.spin,source_index)
        matrix[completed] = values[0]
        matrix.flush()
        completed += 1
        report()


if __name__ == '__main__':
    main()
