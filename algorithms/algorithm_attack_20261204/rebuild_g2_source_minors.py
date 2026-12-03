#!/usr/bin/env python3
"""Reconstruct every selected G2 source-minor entry by symbolic Q0 and dense traces.

This is a fresh source-entry replay, not new cohomology or a quantum-lift claim.
No production C++ derivation evaluator and no scheduler/production guard is used.
The saved integer recipes, rational projector prescription and literal G2 colour
representation are the immutable mathematical inputs. The characteristic-zero
rank implication is the original rational-reduction argument.
"""
import argparse
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import pickle
import resource
import sys
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')
    temporary.replace(path)


def one_spin(task):
    input_root, output_root, spin, cache_bytes, batch_size, seconds = task
    input_root, output_root = Path(input_root), Path(output_root)
    runtime = input_root / 'runtime/work/sp3-native.nosync'
    sys.path.insert(0, str(runtime))
    import numpy as np
    import g2_bmn_complex_v1 as base
    from flint import nmod_mat

    started, started_cpu = time.monotonic(), time.process_time()
    evidence = input_root / 'g2_merged_product_evidence'
    expected_hashes = json.loads((evidence / 'SHA256SUMS.json').read_text())
    path = evidence / ('s%d.pkl' % spin)
    assert sha(path) == expected_hashes[path.name]
    assert sha(evidence / 'frame_manifest.json') == expected_hashes['frame_manifest.json']
    manifest = json.loads((evidence / 'frame_manifest.json').read_text())
    # Hash verification precedes deserializing the user's frozen public payload.
    payload = pickle.loads(path.read_bytes())
    prime = payload['prime']
    assert prime == manifest['prime'] == 1000003
    rank = len(payload['recipes'])
    assert payload['minor'].shape == (rank, rank)
    selected_columns = list(map(int, payload['columns']))
    extra_columns = []
    if spin == 6:
        augmented_path = evidence/'products_s5.pkl'
        assert sha(augmented_path) == expected_hashes[augmented_path.name]
        augmented = pickle.loads(augmented_path.read_bytes())
        extra_columns = sorted(set(map(int, augmented['columns']))-set(selected_columns))
        assert extra_columns == [983, 984, 985, 2196]
    selected_columns += extra_columns
    output_width = len(selected_columns)
    output_root.mkdir(parents=True, exist_ok=True)
    progress_path = output_root / ('s%d-progress.json' % spin)
    matrix_path = output_root / ('s%d-rebuilt.npy' % spin)
    completed = 0
    prior_wall = prior_cpu = 0.0
    if progress_path.exists():
        prior = json.loads(progress_path.read_text())
        assert prior['input_sha256'] == expected_hashes[path.name]
        assert prior['code_sha256'] == sha(__file__)
        assert prior['rank'] == rank and prior['spin'] == spin
        completed = prior['completed_rows']
        rebuilt = np.lib.format.open_memmap(matrix_path, mode='r+')
        assert rebuilt.shape == (rank, output_width)
        assert np.array_equal(rebuilt[:completed, :rank], payload['minor'][:completed])
        prior_wall, prior_cpu = prior['wall_seconds'], prior['cpu_seconds']
    else:
        rebuilt = np.lib.format.open_memmap(matrix_path, mode='w+', dtype=np.int64,
                                           shape=(rank, output_width))

    class CachedFrame(base.native.Frame):
        """Cache exact scalar trace values; all missing traces use NumPy matrix products."""
        def __init__(self, *args, **kwargs):
            super().__init__(*args, **kwargs)
            self.cache = OrderedDict()
            self.cache_size = self.hits = self.misses = 0

        def necklace_values(self, necklaces):
            unique = sorted(set(necklaces))
            missing = [word for word in unique if word not in self.cache]
            self.hits += len(unique) - len(missing)
            self.misses += len(missing)
            # Snapshot all requested live values before any insertion can evict
            # an entry needed later in this request. LRU eviction affects future
            # requests only; current-request references stay alive in answer.
            answer = {word: self.cache[word] for word in unique if word in self.cache}
            fresh = super().necklace_values(missing) if missing else {}
            answer.update(fresh)
            for word in unique:
                value, degree = answer[word]
                if word in self.cache:
                    self.cache.move_to_end(word)
                    continue
                # Scalar multiplication uses int64, including products of two
                # cached values, so keep exact signed int64 residues here.
                value = np.ascontiguousarray(value, dtype=np.int64)
                answer[word] = (value, degree)
                if value.nbytes <= cache_bytes:
                    while self.cache and self.cache_size + value.nbytes > cache_bytes:
                        _, removed = self.cache.popitem(last=False)
                        self.cache_size -= removed[0].nbytes
                    self.cache[word] = (value, degree)
                    self.cache_size += value.nbytes
            return answer

    frames = []
    frame_restrictions = []
    offset = 0
    for degree, meta in sorted(manifest['frames'][str(spin-1)].items(), key=lambda x: int(x[0])):
        degree = int(degree)
        positions = [index for index, column in enumerate(selected_columns)
                     if offset <= column < offset+meta['columns']]
        original_columns = [selected_columns[index]-offset for index in positions]
        offset += meta['columns']
        if not positions:
            continue
        frame = CachedFrame(degree, meta['points'], meta['seed'], prime, k=meta['k'])
        assert frame.ncols == meta['columns']
        ncomp = math.comb(meta['k'], degree)
        points = sorted({column//ncomp for column in original_columns})
        point_index = {point:index for index,point in enumerate(points)}
        local_columns = [point_index[column//ncomp]*ncomp+column%ncomp
                         for column in original_columns]
        # Construct the original full random frame before slicing. These are
        # precisely the requested evaluation functionals, with identical RNG
        # state and literal colour matrices; no cochain space is restricted.
        frame.L = {letter:(odd,np.ascontiguousarray(value[points]))
                   for letter,(odd,value) in frame.L.items()}
        frame.P = len(points)
        frame.ncols = frame.P*frame.cpp
        frames.append((degree, frame, positions, local_columns))
        frame_restrictions.append(dict(degree=degree, original_points=meta['points'],
                                       evaluated_points=points, output_positions=positions,
                                       local_columns=local_columns))

    def report(status):
        value = dict(status=status, group='G2', spin=spin, weights=manifest['weights'],
                     prime=prime, rank=rank, completed_rows=completed,
                     reconstructed_entries=completed*rank,
                     supplemental_entries=completed*len(extra_columns),
                     selected_columns=selected_columns, extra_columns=extra_columns,
                     frame_restrictions=frame_restrictions,
                     input_sha256=expected_hashes[path.name], code_sha256=sha(__file__),
                     wall_seconds=prior_wall + time.monotonic()-started,
                     cpu_seconds=prior_cpu + time.process_time()-started_cpu,
                     peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     trace_cache_hits=sum(frame.hits for _, frame, _, _ in frames),
                     trace_cache_misses=sum(frame.misses for _, frame, _, _ in frames),
                     scope='All completed rows are regenerated from the frozen integer source recipes, modular reduction of the prescribed rational SU3 extremal projector, symbolic Q0, and NumPy dense matrix/exterior products. No production C++ Q0 or source matrix entries enter reconstruction; archived entries are compared only afterwards.')
        if completed == rank:
            determinant = int(nmod_mat(rebuilt[:, :rank].tolist(), prime).det())
            assert determinant == payload['determinant'] and determinant
            value.update(minor_determinant=determinant,
                         reconstructed_matrix_sha256=hashlib.sha256(np.ascontiguousarray(rebuilt).tobytes()).hexdigest(),
                         all_minor_entries_independently_reconstructed=True)
        atomic_json(progress_path, value)
        print(json.dumps({k:value[k] for k in ('status','spin','completed_rows','rank','reconstructed_entries','wall_seconds','cpu_seconds','peak_rss_kib')}) ,flush=True)
        return value

    while completed < rank and time.monotonic()-started < seconds:
        stop = min(completed + batch_size, rank)
        images = []
        for recipe in payload['recipes'][completed:stop]:
            # This pure-Python coefficient path is distinct from the native
            # production projector and direct C++ matrix-derivation kernel.
            expression = base.hw_extremal.project({recipe: 1}, (spin,)+tuple(manifest['weights']), prime)
            image = base.native.sp_census.base.action_expr(expression)
            images.append({word:int(coefficient)%prime for word, coefficient in image.items()
                           if coefficient % prime})
        values = np.zeros((len(images), output_width), dtype=np.int64)
        for degree, frame, positions, local_columns in frames:
            parts = [{word:coefficient for word, coefficient in image.items()
                      if sum(3 <= letter <= 5 for trace in word[1] for letter in trace) == degree}
                     for image in images]
            values[:,positions] = base.original_evaluate(parts, frame)[:,local_columns]
        assert np.array_equal(values[:,:rank], payload['minor'][completed:stop]), (spin, completed)
        if extra_columns:
            selected_rows = list(map(int, augmented['rows']))
            row_index = {row:index for index,row in enumerate(selected_rows) if row < rank}
            col_index = {int(column):index for index,column in enumerate(augmented['columns'])}
            expected_extra = augmented['minor'][np.ix_([row_index[row] for row in range(completed,stop)],
                                                       [col_index[column] for column in extra_columns])]
            assert np.array_equal(values[:,rank:], expected_extra), ('supplemental', spin, completed)
        rebuilt[completed:stop] = values
        rebuilt.flush()
        completed = stop
        report('complete' if completed == rank else 'running')
    return report('complete' if completed == rank else 'partial_budget_reached')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--spins', default='1,2,3,4,5,6,7,8,9')
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--cache-mib', type=int, default=128)
    parser.add_argument('--batch-size', type=int, default=4)
    parser.add_argument('--seconds-per-spin', type=int, default=7200)
    args = parser.parse_args()
    assert 1 <= args.workers <= 2
    assert args.cache_mib >= 0 and args.batch_size >= 1
    # Authenticate every imported frozen source file before starting workers.
    source_manifest = json.loads((args.inputs/'SOURCE_MANIFEST.json').read_text())
    for name, digest in source_manifest.items():
        assert sha(args.inputs/name) == digest, name
    spins = list(map(int,args.spins.split(',')))
    assert len(spins) == len(set(spins)) and set(spins) <= set(range(1,10))
    tasks = [(str(args.inputs.resolve()),str(args.output.resolve()),spin,args.cache_mib*1024**2,
              args.batch_size,args.seconds_per_spin) for spin in spins]
    with ProcessPoolExecutor(max_workers=args.workers, max_tasks_per_child=1) as pool:
        records = list(pool.map(one_spin,tasks))
    result = dict(status='complete_requested_spins' if all(r['status']=='complete' for r in records) else 'partial',
                  full_nine_minor_scope=sorted(spins)==list(range(1,10)),
                  all_nine_source_minors_reconstructed=sorted(spins)==list(range(1,10)) and all(r['status']=='complete' for r in records),
                  records=records, source_files_authenticated=len(source_manifest),
                  source_manifest_sha256=sha(args.inputs/'SOURCE_MANIFEST.json'),
                  recipe_commit='2f268a0fb47a7b17119cda86a95f2fac574648cf',
                  no_new_cohomology_or_quantum_lift_claim=True)
    atomic_json(args.output/'reconstruction.json',result)


if __name__ == '__main__':
    main()
