"""Rescore raw wait4 records and verify complete fixed-gauge receipts."""
from pathlib import Path
from decimal import Decimal
import base64,gzip,re,hashlib,sys,json,os
from controls import historical,exceptional,sha
import inputs

def write_blob(path,d):
    buf=gzip.compress(json.dumps(d,sort_keys=True,separators=(',',':')).encode(),compresslevel=9,mtime=0)
    Path(path).write_bytes(base64.encodebytes(buf))
def read_blob(path):
    p=Path(path);data=p.read_bytes()
    if p.suffix=='.b64':data=base64.b64decode(data)
    if data[:2]==b'\x1f\x8b':data=gzip.decompress(data)
    return json.loads(data)
def capture(folder):
    rows=[]
    for file in Path(folder).glob('*.json'):
        raw=file.read_text().replace(str(Path.cwd()),'$ROOT')
        if 'NUMPY_LIBS' in os.environ:
            raw=raw.replace(os.environ['NUMPY_LIBS'],'$NUMPY_LIBS')
        row=json.loads(raw)
        assert row["label"]==file.stem
        row["log"]=file.with_suffix('.log').read_text()
        rows.append(row)
    out={'calls':sorted(rows,key=lambda row:row['start_ns'])}
    if (Path(folder)/'stop').is_file():out['interruption']=(Path(folder)/'stop').read_text()
    return out

def resources(data,rejected=False):
    previous=0
    cpu_ns=0
    highest=0
    peak=''
    workers=0
    bound=0
    for row in data['calls']:
        assert row['affinity']==data['calls'][0]['affinity'] and len(row['affinity'])==1
        assert previous<=row['start_ns']<=row['stop_ns']
        previous=row['stop_ns']
        assert sha(row['log'].encode())==row['output_sha256']
        for file,expected in row['source_hashes'].items():
            if rejected and file=='records.py':file='rejected_records.py'
            path=Path(file.replace('$ROOT/',''))
            if file in ('../audit.py','../suffix.py'):
                path=Path(file[3:])
            if file=='suffix.cpp':
                from suffix import code
                assert sha(code().encode())==expected
            else:
                assert sha(path.read_bytes())==expected,(path,expected)
        assert row["wait_status"]==0
        assert row['cpu_ns_charged']==int((row['user']+row['system'])*10**9)+10**9
        cpu_ns+=row['cpu_ns_charged']
        a=row['rss_child_KiB']
        b=row['rss_controller_KiB']
        compiler=row['argv'][0]=='g++'
        assert row['rss_bound_bytes']==1024*((2 if compiler else 1)*a+b+2048)
        # All timed noncompiler processes are single workers.
        # GCC -c runs a driver and sequential compiler/assembler helpers.
        # For links, allow driver, collect2, linker and one more helper.
        count=(2 if '-c' in row['argv'] else 4) if compiler else 1
        # Reserve another 32 MiB per invocation for lightweight shell drivers.
        current=(count*a+b)*1024+32*2**20
        if current>highest:highest=current;peak=row['label']
        workers=max(workers,a*1024)
        bound=max(bound,row['rss_bound_bytes'])
    return dict(runs=len(data['calls']),worker_peak_bytes=workers,initial_peak_bound=bound,
        peak_bound_bytes=highest,peak_phase=peak,charged_ns=cpu_ns)
def compare(accepted,rejected):
    baseline=historical()
    rc=resources(rejected,True)
    assert rc["initial_peak_bound"]>778200678 and rc['runs']==3
    assert accepted["interruption"]=='intentional interruption after 3 verified checkpoints\n'
    costs=resources(accepted)
    calls=accepted['calls']
    logs={row['label']:row['log'] for row in calls}
    expected=['source_compile','native_generate','source1','source2','projections',
             'topo_compile','topo_link','reduce_compile','reduce_link']
    for i in range(50):
        if i==3:expected+=['restart0','restart1','restart2']
        expected+=[step+str(i) for step in ('plan','action','reduce','verify')]
    expected+=['restore','ward','controls','certificate']
    assert [row["label"] for row in calls]==expected
    for i in range(3):assert logs['restart'+str(i)]==logs['verify'+str(i)]
    assert logs['source1'].strip()=='1 213104' and logs['source2'].strip()=='2 23055'
    assert json.loads(logs['ward'])==dict(ward_equations=[714,5190,2058],highest_checks=3,terms=6139)
    assert json.loads(logs['controls'])==dict(SU3=baseline,G2=exceptional())
    cert=json.loads(logs['certificate'])
    old=read_blob('algorithms/su3_coupled_rank_20261205/data/native-stages/discovered-50.json.gz')
    rank=0
    ncols=0
    det=1
    nentries=0
    ncharts=0
    for i,(item,t) in enumerate(zip(cert['witnesses'],old['stages'],strict=True)):
        plan=json.loads(logs['plan'+str(i)])
        verify=json.loads(logs['verify'+str(i)])
        rank+=plan['rank']
        ncols+=plan['coordinates']
        assert t['selected_evaluations']==list(range(plan['rank']))
        assert [plan['order'],plan['target'],plan['rank']]==[t['order'],t['target'],t['rank_increment']]
        assert [plan['incident'],plan['coordinates']]==[t['incident_variables'],t['evaluations']]
        assert (item['stage'],verify['stage'])==(i,i)
        assert [verify['rank'],verify['columns']]==t['chart_shape']
        assert verify['rows_sha256']==t['rows_sha256'] and verify['columns_sha256']==t['columns_sha256']
        assert int(re.search('determinant ([0-9]+)',logs['reduce'+str(i)])[1])==item['minor']==t['minor']
        assert item['minor']>0
        det=det*item['minor']%1000033
        nentries+=plan['rank']*plan['incident']
        ncharts+=verify['rank']*verify['columns']
    assert cert["variables"]==77639 and cert["rank"]==cert["augmented_rank"]==rank==50147
    assert cert["free"]==77639-rank==27492
    assert cert["all_evaluations"]==ncols==100307
    assert cert["selected"]==rank and cert["implied"]==ncols-rank
    assert cert['native_minor']==det==926115 and cert['chart_entries']==ncharts==988116718
    assert cert['selected_action_entries']==nentries==643186292 and cert['selected_rhs_entries']==rank
    assert cert['tests']==json.loads(logs['restore'])
    for family in ('first','second'):
        for name in ('free_variables','particular'):
            assert cert['tests'][family][name]==old['archived_solutions'][family][name+'_sha256']
    # Charge both trials, every controller allowance, and 120 seconds for tiny shell helpers.
    charged=costs['charged_ns']+rc['charged_ns']+120*10**9
    assert charged<=int(Decimal(baseline['cpu'])*10**9)
    assert costs['peak_bound_bytes']*10<=baseline['rss_lower_bytes']
    return dict(rejected=rc,accepted=costs,cpu_charge_including_rejected_ns=charged,
                historical=baseline,exceptional=exceptional(),interruption=accepted['interruption'],
                SU3={k:v for k,v in cert.items() if k!='witnesses'})
if __name__=='__main__':
    assert inputs.verify()==116
    prev='rejected.json.gz.b64';current='trial.json.gz.b64'
    if sys.argv[1:]==['--capture']:
        write_blob(prev,capture('rejected/costs'))
        write_blob(current,capture('costs'))
    fresh=sys.argv[1:]==['--replay']
    analysis=compare(capture('costs') if fresh else read_blob(current),read_blob(prev))
    path=Path('summary.json')
    if sys.argv[1:]==['--capture']:path.write_text(json.dumps(analysis,indent=2,sort_keys=True)+'\n')
    if not fresh:assert analysis==json.loads(path.read_bytes())
    print(json.dumps(analysis,sort_keys=True,indent=2))
