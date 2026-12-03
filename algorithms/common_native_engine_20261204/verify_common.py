#!/usr/bin/env python3
"""Common exact verifier for all three imported native calculations.

Only documented basis codecs differ. Matrix validation, rational nilpotence,
all rank bounds, cycle completeness, full duals and row coverage are common.
"""
from fractions import Fraction
from pathlib import Path
import argparse,copy,gzip,hashlib,json,math,subprocess,sys,time
from flint import fmpq_mat,fmpz_mat,nmod_mat

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
REFERENCE_CACHE={}
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):
    path=Path(path);data=path.read_bytes();return json.loads(gzip.decompress(data) if path.suffix=='.gz' else data)
def nonzero(a):return any(a[i,j] for i in range(a.nrows()) for j in range(a.ncols()))
def parse(rows,width):
    result=fmpq_mat(len(rows),width)
    for i,row in enumerate(rows):
        used=set()
        for j,n,d in row:
            assert type(j) is int and 0<=j<width and j not in used,'coordinate frame or duplicate coordinate'
            assert type(n) is int and type(d) is int and n and d>0 and math.gcd(abs(n),d)==1,'incompatible rational field'
            used.add(j);result[i,j]=str(Fraction(n,d))
    return result
def multiply_zero(a,b):
    x,_=a.numer_denom();y,_=b.numer_denom();assert not nonzero(x*y),'native differential/chain identity fails'
def verify_reference(reference):
    path=(ROOT/reference['path']).resolve();assert ROOT in path.parents and path.is_file()
    assert sha(path)==reference['sha256'],'native dictionary/receipt hash mismatch'

def resolve(reference):
    verify_reference(reference);key=(reference['path'],reference['sha256'])
    if key not in REFERENCE_CACHE:REFERENCE_CACHE[key]=read(ROOT/reference['path'])
    value=REFERENCE_CACHE[key]
    for part in reference['json_pointer'].strip('/').split('/'):
        part=part.replace('~1','/').replace('~0','~')
        value=value[int(part)] if isinstance(value,list) else value[part]
    return value

def map_rows(m):
    assert ('rows' in m)!=('rows_reference' in m),'ambiguous or missing map payload'
    return m['rows'] if 'rows' in m else resolve(m['rows_reference'])

def frame_blocks(frame):
    assert ('frames' in frame)!=('frames_reference' in frame),'ambiguous or missing frame payload'
    return frame['frames'] if 'frames' in frame else resolve(frame['frames_reference'])

def verify(c,check_inputs=True):
    assert c['schema']=='common-exact-complex-v1' and c['field']=='Q','incompatible coefficient field'
    assert c['group'] in ['SU3','SO11','G2']
    if check_inputs:
        for reference in c['inputs']:verify_reference(reference)
    assert c.get('independent_native_checks'),'missing independent native reconstruction'
    for check in c['independent_native_checks']:
        verify_reference(check['receipt']);receipt=read(ROOT/check['receipt']['path'])
        for key,value in check['required_fields'].items():assert receipt[key]==value,'incomplete independent native reconstruction'
    spaces={s['id']:s for s in c['spaces']};assert len(spaces)==3
    for s in spaces.values():
        assert s['field']=='Q' and s['complete'] and s['dimension']>=0
        assert s['id'].startswith(c['group']+'-') and s['frame_id']==s['id']+'-native-frame-v1','incompatible native frame'
        assert s['basis_codec'] in ['signed-Gram-relation-recipes','Q0-images-plus-Gram-cycle','empty','divided-full-jet-oriented-traces','rational-BMN-traces']
        if check_inputs and s['basis_source']:
            verify_reference(s['basis_source']);source=read(ROOT/s['basis_source']['path'])
            value=source
            for key in s['basis_pointer'].strip('/').split('/'):value=value[key]
            if s['basis_codec']=='divided-full-jet-oriented-traces':
                assert len(value)==s['stable_dimension']
                assert len(s['native_basis_indices'])==s['dimension'] and len(set(s['native_basis_indices']))==s['dimension']
                assert all(0<=i<len(value) for i in s['native_basis_indices'])
            elif s['basis_codec']=='Q0-images-plus-Gram-cycle':assert len(value)+1==s['dimension']
            else:assert len(value)==s['dimension']
        if s['basis_codec']=='empty':assert s['dimension']==0 and s['basis_source'] is None
    assert len(c['maps'])==2 and len({m['id'] for m in c['maps']})==2,'incomplete or duplicate native maps'
    maps={}
    for m in c['maps']:
        a,b=spaces[m['source']],spaces[m['target']]
        assert m['field']=='Q' and m['source_frame']==a['frame_id'] and m['target_frame']==b['frame_id'],'map frame mismatch'
        assert m['source_grade']==a['grade'] and m['target_grade']==b['grade'],'map grading mismatch'
        assert b['grade']['Y']==a['grade']['Y']+1,'native Q0 length mismatch'
        for key in set(a['grade'])|set(b['grade']):
            if key=='Y':continue
            if key=='spin':assert b['grade'][key]==a['grade'][key]-1,'native BMN spin mismatch'
            else:assert a['grade'][key]==b['grade'][key],'native Q0 charge mismatch'
        rows=map_rows(m)
        assert m['row_ids']==list(range(a['dimension'])) and len(rows)==a['dimension'],'incomplete native row coverage'
        maps[m['id']]=(m,parse(rows,b['dimension']))
    middle=spaces[c['distinguished']]
    incoming=[(m,a) for m,a in maps.values() if m['target']==middle['id']]
    outgoing=[(m,a) for m,a in maps.values() if m['source']==middle['id']]
    assert len(incoming)==len(outgoing)==1
    inc=incoming[0][1];out=outgoing[0][1]
    multiply_zero(inc,out)
    inum,_=inc.numer_denom();onum,_=out.numer_denom()
    ranks=[inum.rank(),onum.rank()];h=middle['dimension']-sum(ranks)
    assert h>=0
    cycles=parse(c['cycles'],middle['dimension']);duals=parse(c['full_duals'],middle['dimension'])
    assert cycles.nrows()==duals.nrows()==h,'incomplete cohomology or dual coverage'
    multiply_zero(cycles,out);multiply_zero(inc,duals.transpose())
    pair=cycles*duals.transpose()
    assert pair==fmpq_mat([[int(i==j) for j in range(h)] for i in range(h)]) if h else pair.nrows()==pair.ncols()==0
    identity_count=0;minor_entries=0
    for frame in c['finite_identity_frames']:
        s=spaces[frame['space']]
        if 'matrix' in frame:
            a=fmpq_mat(frame['matrix']);assert a.nrows()==a.ncols()==s['dimension'] and a.det()
            minor_entries+=a.nrows()*a.ncols()
        else:
            assert frame['codec']=='complete-rational-finite-coordinate-frames'
            covered=[];selected=[];offset=0
            for block in frame_blocks(frame):
                ids=block['indices'];basis=block['basis_rows'];coordinates=block['coordinates'];covered+=ids
                assert len(ids)==len(coordinates) and len(set(ids))==len(ids)
                assert len(block['columns'])==len(basis)==len(block['minor'])
                a=nmod_mat(block['minor'],block['prime']);assert a.nrows()==a.ncols()==len(basis)
                assert int(a.det())==block['determinant_mod_prime']!=0
                coords=parse(coordinates,len(basis))
                for k,j in enumerate(basis):assert [coords[j,l] for l in range(len(basis))]==[int(l==k) for l in range(len(basis))]
                selected.extend(ids[j] for j in basis);offset+=len(basis)
                identity_count+=len(ids)-len(basis);minor_entries+=len(basis)**2
            assert sorted(covered)==list(range(s['stable_dimension'])),'incomplete finite relation coverage'
            assert offset==s['dimension'] and selected==s['native_basis_indices'],'incompatible finite-colour frame'
    assert c['native_regeneration']['all_required_minor_entries_rebuilt'] is True
    return dict(group=c['group'],dimensions=[s['dimension'] for s in c['spaces']],ranks=ranks,cohomology_dimension=h,
        full_cycles=cycles.nrows(),full_duals=duals.nrows(),all_native_rows_checked=inc.nrows()+out.nrows(),
        finite_colour_relations=identity_count,decisive_frame_entries_checked=minor_entries,exact_nilpotence=True,
        every_cycle_and_dual_verified=True,all_required_native_minor_entries_rebuilt=True)

def corruptions(cert):
    trials=[]
    bad=copy.deepcopy(cert);bad['field']='Fp';trials.append(('field',bad))
    bad=copy.deepcopy(cert);bad['maps'][0]['source_frame']='another-frame';trials.append(('frame',bad))
    bad=copy.deepcopy(cert);bad['maps'][0]['source_grade']={'Y':-1};trials.append(('grading',bad))
    bad=copy.deepcopy(cert)
    nonempty=next(m for m in bad['maps'] if map_rows(m));rows=copy.deepcopy(map_rows(nonempty))
    nonempty.pop('rows_reference',None);nonempty['rows']=rows[:-1];nonempty['row_ids']=nonempty['row_ids'][:-1];trials.append(('row-coverage',bad))
    results=[]
    for name,bad in trials:
        try:verify(bad,False)
        except (AssertionError,ValueError,KeyError):results.append(name)
        else:raise AssertionError('accepted corrupted '+name)
    return results

def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');a=p.parse_args();started=time.monotonic();records=[];rejections={}
    if not all((ROOT/'algorithms/su3_generator_20261124/certificate'/name).exists() for name in ['basis.json.gz','frames.json.gz','maps.json.gz']):
        subprocess.run([sys.executable,str(ROOT/'algorithms/su3_generator_20261124/assemble_artifacts.py')],check=True)
    for group in ['SU3','SO11','G2']:
        cert=read(HERE/(group+'-common.json.gz'));r=verify(cert);records.append(r);print(json.dumps(r),flush=True)
        if a.self_test:rejections[group]=corruptions(cert)
    result=dict(passed=True,schema='common-exact-complex-v1',records=records,rejected_corruptions=rejections,
        implementation_sha256=sha(__file__),seconds=time.monotonic()-started)
    (HERE/'common-verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'}),flush=True)

if __name__=='__main__':main()
