#!/usr/bin/env python3
"""Assemble authenticated G2 prefixes and disjoint independently computed rows.

Only a gap-free, nonoverlapping partition of every source row can produce the
full reconstruction receipt. Frozen numerical minors are comparison targets;
the output arrays consist solely of independently reconstructed input arrays.
"""
import argparse
import hashlib
import json
from pathlib import Path
import pickle
import resource
import sys
import time

from rebuild_g2_source_minors_derived import atomic_json, sha


def array_sha(array):
    import numpy as np
    return hashlib.sha256(np.ascontiguousarray(array,dtype=np.int64).tobytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs',type=Path,required=True)
    parser.add_argument('--prefixes',type=Path,required=True)
    parser.add_argument('--ranges',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--controls',type=Path,required=True)
    args=parser.parse_args()
    import numpy as np
    from flint import nmod_mat
    started=time.monotonic()
    source_manifest=json.loads((args.inputs/'SOURCE_MANIFEST.json').read_text())
    for name,digest in source_manifest.items():
        assert sha(args.inputs/name)==digest,name
    sys.path.insert(0,str(args.inputs/'runtime/work/sp3-native.nosync'))
    import g2_bmn_complex_v1 as native
    native.native.configure(1000003)
    assert not native.native.sp_census.base.exact_hw((10,5,5,5),0)
    lie_algebra_controls=native.native.g2_basis()[1]
    evidence=args.inputs/'g2_merged_product_evidence'
    hashes=json.loads((evidence/'SHA256SUMS.json').read_text())
    for name,digest in hashes.items():
        assert sha(evidence/name)==digest,name
    prefix_manifest=json.loads((args.prefixes/'PREFIX_MANIFEST.json').read_text())
    assert sorted(map(int,prefix_manifest['spins']))==list(range(1,10))
    controls=json.loads(args.controls.read_text())
    assert controls['status']=='all_derived_matrix_and_independent_symbolic_Q0_controls_passed'
    code_dir=Path(__file__).resolve().parent
    allowed_prefix_drivers=[code_dir/name for name in
                           ('rebuild_g2_source_minors_derived.py','rebuild_g2_source_minors_cpp.py',
                            'rebuild_g2_source_minors.py','versions/cpp_full_multiply/rebuild_g2_source_minors_cpp.py',
                            'prepare_g2_prefixes.py')]
    allowed_hashes={sha(path) for path in allowed_prefix_drivers}
    range_driver=sha(code_dir/'rebuild_g2_source_rows.py')
    backend_sources={name:sha(code_dir/name) for name in
                     ('derived_trace_backend.py','trace_values_derived.cpp','derived_q0.py')}
    for key,name in [('kernel_sha256','trace_values_derived.cpp'),
                     ('bridge_sha256','derived_trace_backend.py'),('derived_Q0_sha256','derived_q0.py')]:
        assert controls[key]==backend_sources[name]
    ranges=[]
    for path in sorted(args.ranges.glob('s*-rows-*.json')):
        receipt=json.loads(path.read_text())
        assert receipt['status']=='complete_range',path
        assert receipt['code_sha256']==range_driver
        assert receipt['backend_sources']==backend_sources
        assert receipt['compiled_library_sha256']==controls['library_sha256']
        assert receipt['trace_backend_controls_sha256']==sha(args.controls)
        assert receipt['source_manifest_sha256']==sha(args.inputs/'SOURCE_MANIFEST.json')
        ranges.append((path,receipt))
    args.output.mkdir(parents=True,exist_ok=True)
    records=[]
    used_ranges=set()
    for spin in range(1,10):
        payload=pickle.loads((evidence/('s%d.pkl'%spin)).read_bytes())
        rank=len(payload['recipes']);prime=payload['prime']
        for word in payload['recipes']:
            counts=native.native.sp_census.base.count(word)
            assert sum(counts[3:6])+2*counts[6]==spin
            assert (counts[0]+counts[4]+counts[5]+counts[6],
                    counts[1]+counts[3]+counts[5]+counts[6],
                    counts[2]+counts[3]+counts[4]+counts[6])==(5,5,5)
        selected=list(map(int,payload['columns']));extra=[]
        if spin==6:
            augmented=pickle.loads((evidence/'products_s5.pkl').read_bytes())
            extra=sorted(set(map(int,augmented['columns']))-set(selected))
            assert extra==[983,984,985,2196]
        selected+=extra
        entry=prefix_manifest['spins'][str(spin)]
        prefix_receipt_path=args.prefixes/('s%d-progress.json'%spin)
        prefix_matrix_path=args.prefixes/('s%d-rebuilt.npy'%spin)
        assert sha(prefix_receipt_path)==entry['receipt_sha256']
        assert sha(prefix_matrix_path)==entry['matrix_file_sha256']
        previous=json.loads(prefix_receipt_path.read_text())
        assert previous['code_sha256'] in allowed_hashes
        assert previous['input_sha256']==hashes['s%d.pkl'%spin]
        assert previous['spin']==spin and previous['rank']==rank
        assert previous['selected_columns']==selected
        completed=previous['completed_rows']
        assert 0<=completed<=rank
        prefix=np.load(prefix_matrix_path,allow_pickle=False)
        assert prefix.shape==(rank,len(selected))
        assert array_sha(prefix[:completed])==entry['completed_prefix_sha256']
        assert np.array_equal(prefix[:completed,:rank],payload['minor'][:completed])
        rebuilt=np.zeros((rank,len(selected)),dtype=np.int64)
        rebuilt[:completed]=prefix[:completed]
        parts=([dict(kind='authenticated_completed_prefix',first_row=0,stop_row=completed,
                     receipt_sha256=entry['receipt_sha256'],receipt=previous)] if completed else [])
        intervals=sorted(((path,r) for path,r in ranges if r['spin']==spin),
                         key=lambda item:item[1]['first_row'])
        for path,receipt in intervals:
            assert receipt['first_row']==completed,('gap_or_overlap',spin,completed,receipt['first_row'])
            assert receipt['rank']==rank and receipt['prime']==prime
            assert receipt['selected_columns']==selected and receipt['extra_columns']==extra
            assert receipt['input_sha256']==hashes['s%d.pkl'%spin]
            stop=receipt['stop_row']
            assert completed<stop<=rank
            assert receipt['completed_interval_rows']==stop-completed and receipt['next_row']==stop
            values=np.load(path.parent/receipt['matrix_file'],allow_pickle=False)
            assert values.shape==(stop-completed,len(selected))
            assert array_sha(values)==receipt['reconstructed_matrix_sha256']
            assert np.array_equal(values[:,:rank],payload['minor'][completed:stop])
            rebuilt[completed:stop]=values
            parts.append(dict(kind='independent_row_interval',first_row=completed,stop_row=stop,
                              receipt_sha256=sha(path),receipt=receipt))
            completed=stop
            used_ranges.add(str(path))
        assert completed==rank,('incomplete_source',spin,completed,rank)
        assert np.array_equal(rebuilt[:,:rank],payload['minor'])
        if extra:
            row_index={int(row):i for i,row in enumerate(augmented['rows']) if row<rank}
            column_index={int(column):i for i,column in enumerate(augmented['columns'])}
            expected=augmented['minor'][np.ix_([row_index[i] for i in range(rank)],
                                             [column_index[column] for column in extra])]
            assert np.array_equal(rebuilt[:,rank:],expected)
        determinant=int(nmod_mat(rebuilt[:,:rank].tolist(),prime).det())
        assert determinant==payload['determinant']!=0
        matrix_path=args.output/('s%d-rebuilt.npy'%spin)
        temporary=matrix_path.with_suffix('.npy.tmp')
        with temporary.open('wb') as handle:
            np.save(handle,rebuilt,allow_pickle=False)
        temporary.replace(matrix_path)
        record=dict(status='complete',group='G2',spin=spin,weights=previous['weights'],prime=prime,
            rank=rank,completed_rows=rank,reconstructed_entries=rank**2,
            supplemental_entries=rank*len(extra),selected_columns=selected,extra_columns=extra,
            input_sha256=hashes['s%d.pkl'%spin],code_sha256=sha(__file__),
            backend='authenticated_gap_free_assembly_of_independently_computed_source_rows',
            construction_parts=parts,source_part_drivers=sorted({part['receipt']['code_sha256'] for part in parts}),
            reconstructed_matrix_sha256=array_sha(rebuilt),minor_determinant=determinant,
            all_minor_entries_independently_reconstructed=True,
            native_recipe_gradings_checked=rank,
            exact_gap_free_row_coverage=[[part['first_row'],part['stop_row']] for part in parts],
            wall_seconds=sum(part['receipt']['wall_seconds'] for part in parts),
            cpu_seconds=sum(part['receipt']['cpu_seconds'] for part in parts),
            peak_rss_kib=max(part['receipt']['peak_rss_kib'] for part in parts),
            timing_semantics='Wall seconds are the sum of part wall times, including historical validated prefixes; parallel intervals overlap in real time. Peak is the largest recorded part process, not aggregate machine RSS. No performance gate is claimed.',
            scope='Every source row belongs to exactly one authenticated prefix or independently evaluated interval. All primary and supplemental coordinates are checked. All predecessor code, backend and prefix lineage is retained without substituting archived numeric entries.')
        atomic_json(args.output/('s%d-progress.json'%spin),record)
        records.append(record)
        print(json.dumps(dict(spin=spin,rank=rank,coverage=record['exact_gap_free_row_coverage'],
                              reconstructed_entries=rank**2,determinant=determinant)),flush=True)
    assert used_ranges=={str(path) for path,_ in ranges},'unused row interval'
    assert sum(record['reconstructed_entries'] for record in records)==9653904
    assert sum(record['supplemental_entries'] for record in records)==4264
    result=dict(status='complete_requested_spins',full_nine_minor_scope=True,
        all_nine_source_minors_reconstructed=True,records=records,
        source_files_authenticated=len(source_manifest),
        source_manifest_sha256=sha(args.inputs/'SOURCE_MANIFEST.json'),
        recipe_commit='2f268a0fb47a7b17119cda86a95f2fac574648cf',
        trace_backend_controls_sha256=sha(args.controls),
        prefix_manifest_sha256=sha(args.prefixes/'PREFIX_MANIFEST.json'),
        range_driver_sha256=range_driver,assembly_driver_sha256=sha(__file__),
        source_minor_entries=9653904,supplemental_source_entries=4264,
        all_source_rows_have_unique_reconstruction_provenance=True,
        native_recipe_gradings_checked=sum(record['rank'] for record in records),
        exact_spin10_character_dimension=0,
        no_cochains_above_spin9='Native letter grades imply 3*spin <= 2*theta_degree=30. Spin10 has only five field strengths and its freshly computed exact character is zero.',
        integral_G2_lie_algebra_controls=lie_algebra_controls,
        assembly_wall_seconds=time.monotonic()-started,
        assembly_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        no_new_cohomology_or_quantum_lift_claim=True)
    atomic_json(args.output/'reconstruction.json',result)


if __name__=='__main__':
    main()
