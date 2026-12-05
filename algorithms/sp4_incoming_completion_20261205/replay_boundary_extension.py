#!/usr/bin/env python3
"""Replay the new rank-116 boundary minor from public exact inputs.

The 115 previously independently certified feature rows are authenticated from
the public split archive. The additional full native identity and Q0 image are
reconstructed both over integers and modulo the prime. No cached new output
polynomial is used as input. For the separate native implementation see the
independent verifier in this directory.
"""
import argparse,gzip,hashlib,io,json,resource,tarfile,time
from pathlib import Path
import exact_identity_action as exact
from flint import nmod_mat
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent

def sha(raw):return hashlib.sha256(raw).hexdigest()

def run(output):
    started=time.process_time_ns();wall=time.monotonic_ns()
    source=ROOT/'algorithms/sp4_incoming_20261204'
    archive=json.loads((source/'FROZEN_INPUTS_ARCHIVE.json').read_text())
    pieces=[]
    for part in archive['parts']:
        data=(source/part['path']).read_bytes();assert sha(data)==part['sha256'];pieces.append(data)
    raw=b''.join(pieces);assert sha(raw)==archive['sha256']
    with tarfile.open(fileobj=io.BytesIO(raw),mode='r:gz') as stream:
        oldraw=stream.extractfile('packed-rank-Y11.json').read()
        reviewraw=stream.extractfile('independent-packed-Y11.json').read()
    assert sha(oldraw)=='b4ff02103ade2e424bb71b79c54ba9c86f992d53fd9ec710c008e59cff7dd3e4'
    assert sha(reviewraw)=='00d38581cf40856f47b73911bade843cb4bd211271b319dbd333342daf975ffe'
    old=json.loads(oldraw);review=json.loads(reviewraw)
    assert review['passed'] and review['certified_rank_lower_bound']==115
    assert old['original_source_pins']==exact.engine.original.pins()
    packet=json.loads((HERE/'boundary-rank116.json').read_text())
    assert packet['rows'][:115]==old['rows']
    for left,right in zip(packet['selected_recipes'][:115],old['selected_recipes']):
        assert left['letters']==right['letters'] and left['pattern']==right['pattern']
    recipe=packet['selected_recipes'][115]
    actual=exact.highest(exact.pfaffian(recipe['letters'],recipe['pattern']))
    image=exact.q(actual);assert not exact.q(image)
    modular=exact.engine.highest(exact.engine.pfaffian(recipe['letters'],recipe['pattern']))
    modular_image=exact.engine.q(modular)
    word=min(modular);factor=actual[word]%exact.P*pow(modular[word],-1,exact.P)%exact.P
    assert {w:c%exact.P for w,c in actual.items() if c%exact.P}=={w:c*factor%exact.P for w,c in modular.items()}
    assert {w:c%exact.P for w,c in image.items() if c%exact.P}=={w:c*factor%exact.P for w,c in modular_image.items()}
    row=exact.engine.full_features(modular_image);assert row==packet['rows'][115]
    rows=old['rows']+[row];columns=packet['minor']['columns']
    assert len(rows)==len(columns)==116
    determinant=int(nmod_mat([[row[j] for j in columns] for row in rows],exact.P).det())
    assert determinant==packet['minor']['determinant']==877617
    report={'schema':'Sp4-boundary116-public-replay-v1','passed':True,'rank_lower_bound':116,'prime':exact.P,'determinant':determinant,'inherited_replayed_rows':115,'new_rebuilt_rows':1,'new_source_terms':len(actual),'new_full_image_terms':len(image),'integer_nilpotence':True,'integer_to_modular_scalar':factor,'new_source_digest':exact.digest(actual),'new_image_digest':exact.digest(image),'input_archive_sha256':archive['sha256'],'inherited_rank115_certificate_sha256':sha(oldraw),'inherited_rank115_review_sha256':sha(reviewraw),'new_rank116_packet_sha256':sha((HERE/'boundary-rank116.json').read_bytes()),'native_pins':exact.engine.original.pins(),'source_sha256':{str(p.relative_to(ROOT)):exact.engine.original.sha(p) for p in (Path(__file__),Path(exact.__file__))},'cpu_ns':time.process_time_ns()-started,'wall_ns':time.monotonic_ns()-wall,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'This reuses the accepted independent 115-row replay. The additional row is fully reconstructed; the determinant contains all 116 rows. No full 132-dimensional source basis is claimed.'}
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:report[k] for k in ('passed','rank_lower_bound','determinant','new_source_terms','new_full_image_terms','cpu_ns','peak_rss_kib')}),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--out',type=Path,required=True);a=parser.parse_args()
    resource.setrlimit(resource.RLIMIT_CPU,(120,130));resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    run(a.out)
