#!/usr/bin/env python3
"""Complete G2 endpoint import, with every required native minor entry rebuilt.

The direct dense Python matrix/exterior evaluator is independent of the
production C++ derivative evaluator. No source entry is taken on trust.
"""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib,json,pickle,sys,time
import numpy as np
from flint import nmod_mat
from engine import Evaluation,matrix,matrix_data,pivots

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
RUNTIME=ROOT/'algorithms/bmn_rank_certificates_20261117/runtime/work/sp3-native.nosync'
EVIDENCE=ROOT/'algorithms/bmn_rank_certificates_20261117/g2_merged_product_evidence'
sys.path.insert(0,str(RUNTIME))
import g2_bmn_native_v1 as gauge
import hw_extremal
from sp_projected_basis import evaluate

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def encode(expr):return [[[[list(path) for path in w[0]],[list(t) for t in w[1]]],Fraction(c).numerator,Fraction(c).denominator] for w,c in sorted(expr.items())]
def reduced(expr,prime):
    return {w:Fraction(c).numerator*pow(Fraction(c).denominator,-1,prime)%prime for w,c in expr.items() if c}

def main():
    start=time.monotonic();manifest=json.loads((EVIDENCE/'frame_manifest.json').read_text())
    hashes=json.loads((EVIDENCE/'SHA256SUMS.json').read_text())
    for name in ['s9.pkl','s8.pkl','frame_manifest.json']:
        assert sha(EVIDENCE/name)==hashes[name]
    weights=tuple(manifest['weights']);prime=manifest['prime'];gauge.configure(prime)
    dimensions={spin:{int(d):int(n) for d,n in gauge.sp_census.base.exact_hw((spin,)+weights,0).items() if n} for spin in [8,9,10]}
    assert sum(dimensions[9].values())==10 and sum(dimensions[8].values())==82 and not dimensions[10]
    p9=pickle.loads((EVIDENCE/'s9.pkl').read_bytes());p8=pickle.loads((EVIDENCE/'s8.pkl').read_bytes())
    sources=[hw_extremal.project({w:1},(9,)+weights) for w in p9['recipes']]
    complement=[hw_extremal.project({w:1},(8,)+weights) for w in p8['recipes']]
    assert len(sources)==10 and len(complement)==72
    images=[gauge.sp_census.base.action_expr(e) for e in sources]
    for e in sources+complement+images:
        assert not hw_extremal.action(e,0,1) and not hw_extremal.action(e,1,2)
        assert all(Fraction(c).denominator%prime for c in e.values())
    assert all(not gauge.sp_census.base.action_expr(e) for e in images)
    targets=images+complement;frames={}
    for degree,metadata in sorted((int(d),v) for d,v in manifest['frames']['8'].items()):
        frames[degree]=gauge.Frame(degree,metadata['points'],metadata['seed'],prime,k=metadata['k'])
    def eval_all(expressions):
        result=[]
        for degree,frame in frames.items():
            parts=[reduced({w:c for w,c in e.items() if sum(3<=l<=5 for tr in w[1] for l in tr)==degree},prime) for e in expressions]
            result.append(evaluate(parts,frame))
        return np.concatenate(result,axis=1)
    values=eval_all(targets)
    assert np.array_equal(values[:10,p9['columns']],p9['minor'])
    archived=nmod_mat(p9['minor'].tolist(),prime)
    assert int(archived.det())==p9['determinant']!=0
    full=nmod_mat(values.tolist(),prime);r,rank=full.rref();assert rank==82
    columns=[next(j for j in range(r.ncols()) if r[i,j]) for i in range(rank)]
    minor=values[:,columns];det=int(nmod_mat(minor.tolist(),prime).det());assert det
    # A modular nonzero minor proves independence, but modular equality does
    # not prove a rational identity. Build a separate exact integer frame for
    # the coordinate oracle, without reducing the gauge matrices modulo p.
    gauge_data=json.loads((HERE/'gauge-data.json').read_text())['G2']
    ordinary=[{w[1]:Fraction(c) for w,c in e.items()} for e in targets]
    exact_columns=[];exact_frames=[]
    for degree,dimension in sorted(dimensions[8].items()):
        local=[];seeds=[];rank=0
        selected_parts=[{w:c for w,c in e.items() if sum(3<=l<=5 for tr in w for l in tr)==degree} for e in ordinary]
        for trial in range(4*dimension+12):
            if rank==dimension:break
            seed=2026120499+degree*10000+trial
            frame=Evaluation(gauge_data,degree,seed)
            col=[frame.expression(e) for e in selected_parts]
            candidate=matrix(list(map(list,zip(*(local+[col])))))
            newrank=candidate.rank();assert newrank<=dimension
            if newrank>rank:local.append(col);seeds.append(seed);rank=newrank
        assert rank==dimension
        exact_columns.extend(local);exact_frames.append(dict(degree=degree,seeds=seeds))
    exact_minor=matrix(list(map(list,zip(*exact_columns))))
    assert exact_minor.nrows()==82 and exact_minor.ncols()==82 and exact_minor.det()
    result=dict(schema='common-native-import-v1',group='G2',field='Q',prime=prime,source_spin=9,target_spin=8,weights=list(weights),level=30,
        source_dimension=10,target_dimension=82,incoming_dimension=0,rank=10,cohomology_dimension=0,
        source_basis=[encode(e) for e in sources],target_basis=[encode(e) for e in targets],
        map_rows=[[[i,1,1]] for i in range(10)],incoming_rows=[],cycles=[],full_duals=[],
        character_dimensions={str(s):{str(d):n for d,n in ds.items()} for s,ds in dimensions.items()},
        source_recipes=repr(p9['recipes']),target_complement_recipes=repr(p8['recipes']),
        original_minor_columns=list(map(int,p9['columns'])),original_minor=p9['minor'].tolist(),original_minor_determinant=int(p9['determinant']),
        target_injectivity_columns=columns,target_injectivity_minor=minor.tolist(),target_injectivity_determinant=det,
        target_frames=manifest['frames']['8'],independent_rebuilt_archived_coordinates=100,
        rational_target_frames=exact_frames,rational_target_minor=matrix_data(exact_minor),
        rational_target_minor_determinant=str(exact_minor.det()),
        independent_rebuilt_target_coordinates=int(values.size),all_required_minor_entries_rebuilt=True,
        finite_relations=dict(representation='Complete native polynomial coordinate oracle',
            proof='All82 target polynomials are highest-weight gauge invariants. Their full82 modular minor proves independence. A separately rebuilt rational82 frame is also invertible; the exact character dimension82 proves this rational frame injective on the full native space. Rational equality in that frame is equivalent to equality modulo every finite-colour identity. No modular zero is promoted to a rational identity. The source10 is complete by its nonzero outgoing10 minor and exact dimension10.',
            source_basis_relations=[],target_basis_relations=[]),
        hashes={str((EVIDENCE/name).relative_to(ROOT)):sha(EVIDENCE/name) for name in ['s9.pkl','s8.pkl','frame_manifest.json']},
        input_hashes_verified=True,native_nilpotence_on_every_source=True,
        no_larger_column_claim=True,seconds=time.monotonic()-start)
    (HERE/'G2-endpoint-import.json').write_text(json.dumps(result,separators=(',',':'),sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['source_basis','target_basis','map_rows','source_recipes','target_complement_recipes','original_minor','target_injectivity_minor','rational_target_minor','rational_target_minor_determinant']}),flush=True)

if __name__=='__main__':main()
