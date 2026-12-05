"""Bounded development control; not a production rank trial."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import hashlib,json,resource,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent
resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,)*2)
resource.setrlimit(resource.RLIMIT_CPU,(150,155))
start=time.process_time_ns(); wall=time.monotonic_ns()
report={'scope':'Development correctness/performance control; no rank or score claim','completed':[],'passed':False}
try:
    registration=json.loads((HERE/'pilot-registration.json').read_text())
    for path,expected in registration['pins'].items():
        assert hashlib.sha256((HERE/path).read_bytes()).hexdigest()==expected,path
    import numpy as np
    from native_albert import NativeAlbert,half_tape
    from reference import literal_half_entries,forward_direction
    bank=json.loads((HERE.parent/'f4_native_checkpoint_20261204/albert_bank/candidates.json').read_text())
    native=NativeAlbert(202612047100,1009)
    for candidate_id in (0,17):
        before=time.process_time_ns()
        row=native.evaluate(bank['candidates'][candidate_id],bank['half_patterns'])
        scalar,gradient=row['scalar'],row['gradient']
        contractions=gradient@native.coefficients[:4].T%1009
        for i,w in enumerate((4,4,4,2)):
            assert int(contractions[i,i])==w*scalar%1009
        assert int(np.trace(contractions))%1009==14*scalar%1009
        for j in range(4):
            for i in range(4):
                if i!=j and (j==3 or i<3):assert contractions[j,i]==0
        record={'candidate_id':candidate_id,'scalar':scalar,'gradient':gradient.tolist(),'middle_preimage':row['middle_preimage'].tolist(),
                'evaluation_CPU_ns':time.process_time_ns()-before,'full_coordinate_count':208,'preimage_count':312,
                'Euler_and_all_flavour_checks':True,'Q0_preimage_check':row['Q0_preimage_check']}
        report['completed'].append(record)
        (HERE/'pilot-receipt.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    entries=[(0,1,2,3),(4,5,6,7),(8,9,10,11),(12,13,14,15)]
    controls=[]
    candidate=bank['candidates'][17]
    for side,base,pattern in [('left',native.lower,bank['half_patterns'][candidate['left_half']]),('right',native.upper,bank['half_patterns'][candidate['right_half']])]:
        tape,index=half_tape(base,native.first,native.commutators,pattern,1009,side=='left')
        actual=[int(tape.values[index][coordinate]) for coordinate in entries]
        expected=literal_half_entries(base,native.first,pattern,side,entries,1009)
        assert actual==expected,(side,actual,expected)
        controls.append({'side':side,'indices':entries,'values':actual,'literal_word_match':True})
        del tape
    report['literal_half_controls']=controls
    direction=np.zeros((4,26,26),dtype=np.float64);direction[0]=native.generators[0]
    scalar,dual=forward_direction(native,candidate,bank['half_patterns'],direction)
    assert scalar==report['completed'][1]['scalar']
    assert dual==report['completed'][1]['gradient'][0][0]
    report['independent_forward_dual_control']={'candidate_id':17,'native_coordinate':0,'scalar':scalar,'derivative':dual,'matched':True}
    report['passed']=True
except BaseException as error:
    report['error']=repr(error);report['traceback']=traceback.format_exc()
    raise
finally:
    report['CPU_ns']=time.process_time_ns()-start
    report['wall_ns']=time.monotonic_ns()-wall
    report['peak_RSS_bytes']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
    report['receipt_sha256']=hashlib.sha256(json.dumps(report,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    (HERE/'pilot-receipt.json').write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('completed','literal_half_controls')}),flush=True)
