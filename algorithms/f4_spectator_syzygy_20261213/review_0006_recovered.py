"""Rebuild the complete 0004/0 block and audit the 0005 recovery.
Inputs are the immutable GitHub Actions ZIPs, named github-actions-artifact-ID.zip.
The 33-block aggregate is deliberately NOT a full RHS (0013,0022 absent).
"""
import hashlib,json,sys,zipfile
from pathlib import Path
from fractions import Fraction as F
from math import lcm

PINS={
17125106720:'0e657f5aa991139ac44d6a58ba5566b9b7ae4419d2d24190aadb7168d4c72046',
17205512759:'87ec8226c3e3bb34bd62a322d8a3fe937f03234e6819fdfd5059aed5a16876c5',
17261453077:'34b6e21992d651c5c29b4b6beef39da3a07eaa6c3be59801d5c9b659a7d46081',
17259659074:'3ea2e2eaf3f8cc88372d7118690a2ea5d0fc6a7f982b4b743d9a1f53ff738a62',
17273178782:'d170c99a14f4a891b5bf45b415e23ca30c78c76c39165d3a446fce3a242ddb1d',
17279797889:'c77db6381e13281e87becc3aa1dac3138a6b178baa50b28758fc99380bf1b1b7',
17280384772:'4642161ad5ce7a98cfa15d4e1a1dd7397176a93f468d29c8691ecc128f484917',
17283367873:'a8c784b6c6ac464b5682078a05706dd8ad94464bf72a161d14afc89f65b5ea77',
17288423985:'810ad60cf4074d0c267e9054cb2e0c9d240f8600159d35125c0cefcd968c9769',
17287420763:'9b0cf5449a86ef92bb36fde8422f4bae6f61db1a9e10871250e3a8a18a659331',
17306337910:'ebd9a48445c1eb62b981747dbed4c0c3e040cd45adacc386a158ad9368db2893',
17310248348:'ae343414af69cc306fade7989e14208cdc764fd40789451db111a39190a809c9',
17314595512:'e5006fdf5821a24e68cc510cbe839461b70ce575c48098c4651f7a492dce8ca4',
17307096718:'cb6846884d43db46e0b7084704e0bc65ccee9ce18958d16d98533bc5ce1a730b',
17313517583:'67c5a6b287b90dcf0f55554a6c5d65dde6ced1f12fe7cba80d1142e5c598b0cf',
17317699772:'8f015d55f87ca1c0bbd721f2437607066522401cbe5a0731c3783b2226db10ee',
17318400549:'d8f35426cbcc4135e80dfc5181d2acb53319d1e0d2e314c29c513da6acc3c5e6',
17317854006:'0d303445ec6daaea3c7274ccc7b8e77fa0192389c2afe172a4dfee05c06e8466'}
ACTIVE='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
INPUTS=['c8e7a3243e8e2283df669e4b41deb9cab336fb7293a2b52c9a5725c1c9b75c13','4a8f2bb99b770be92b518d3dc9b72fe23906db26d8becb20ac8923e62c710cfe']
N=3351*5
sha=lambda b:hashlib.sha256(b).hexdigest()
def rows(raw,label=None):
    lines=raw.decode().splitlines()
    if label is not None: assert lines.pop(0).split()==[label,'3351']
    assert len(lines)==3351 and all(len(l.split())==5 for l in lines)
    return tuple(F(x) for l in lines for x in l.split())
def encode(vals):
    return ''.join(' '.join(map(str,vals[i:i+5]))+'\n' for i in range(0,N,5)).encode()
def summation(items):
    assert all(len(x)==N for x in items)
    result=[]
    for xs in zip(*items):
        d=lcm(*(x.denominator for x in xs))
        y=F(sum(x.numerator*(d//x.denominator) for x in xs),d)
        assert y==sum(reversed(xs),F(0))
        result.append(y)
    return tuple(result)
def main(directory,out):
    z={}
    for id,digest in PINS.items():
        p=directory/f'github-actions-artifact-{id}.zip'
        assert sha(p.read_bytes())==digest
        z[id]=zipfile.ZipFile(p)
        assert z[id].testzip() is None and len(set(z[id].namelist()))==len(z[id].namelist())
    blocks={};hashes={}
    def add(label,raw):
        assert label in ACTIVE and label not in blocks
        blocks[label]=rows(raw,label);hashes[label]=sha(raw)
    def shard(id,prefix='',column=0,admit=True):
        a=z[id];r=json.loads(a.read(prefix+'shard.json'))
        assert r['column']==column and r['active']==ACTIVE and r['input_sha256']==INPUTS[column] and r['exact_sum_checks']==N
        assert set(r['selected'])==set(r['blocks'])
        res={}
        for label,digest in r['blocks'].items():
            raw=a.read(prefix+'block-'+label+'.txt');assert sha(raw)==digest
            res[label]=rows(raw,label)
            if admit: add(label,raw)
        return res
    a=z[17125106720];prefix='factor-checkpoints/'
    assert sha(a.read(prefix+'input.txt'))==INPUTS[0]
    for label in ['0000','0002','0003']:
        raw=a.read(prefix+'block-'+label+'.txt');assert not any(rows(raw,label));add(label,raw)
    for id in [17205512759,17261453077,17259659074,17273178782,17279797889,17280384772,17283367873,17288423985,17287420763]: shard(id)
    assert all(not any(blocks[l]) for l in json.loads(z[17205512759].read('shard.json'))['selected'])
    terminal=[510,611,662,954,1988,2039,2193];parts=[];logs=[]
    for part,id in enumerate([17306337910,17310248348,17314595512,17307096718]):
        a=z[id];r=json.loads(a.read('terminal-shard.json'));raw=a.read('terminal-0004.txt')
        assert r['column']==0 and r['part']==part and r['label']=='0004' and r['active']==ACTIVE
        assert r['input_sha256']==INPUTS[0] and r['exact_sum_checks']==N and sha(raw)==r['partial_sha256']
        assert r['source_sha256']=='33e237b9e56c2af4ccc1098dcbebe18f7323b47bcd76025afc7892e28ec97aec'
        assert r['all_terminal_ids']==terminal and r['selected_terminal_ids']==terminal[part::4]
        log=a.read('stderr.txt').decode();logs.append(log)
        assert [x for x in log.splitlines() if x.startswith('TERMINAL_ALL ')]==['TERMINAL_ALL '+' '.join(map(str,terminal))]
        assert [x for x in log.splitlines() if x.startswith('TERMINAL_SELECTED ')]==['TERMINAL_SELECTED '+str(part)+' '+' '.join(map(str,terminal[part::4]))]
        assert len([x for x in log.splitlines() if x.startswith('BLOCK_COMPLETE 0004 3351 ')])==1
        v=rows(raw,'0004');assert v==rows(a.read('stdout.txt'));parts.append(v)
    assert sorted(x for p in range(4) for x in terminal[p::4])==terminal
    total=summation(parts);raw=b'0004 3351\n'+encode(total);add('0004',raw)
    out.mkdir(exist_ok=False);(out/'block-0004.txt').write_bytes(raw)
    (out/'stdout.txt').write_bytes(encode(total));(out/'input.sha256').write_text(INPUTS[0]+'\n')
    log=''.join(logs).replace('BLOCK_COMPLETE 0004 ','TERMINAL_PART_BLOCK_COMPLETE 0004 ')
    log+=f'BLOCK_COMPLETE 0004 3351 TERMINAL_PARTS 4 SHA256 {sha(raw)}\n'
    (out/'stderr.txt').write_text(log)
    (out/'shard.json').write_text(json.dumps(dict(column=0,group='0004',selected=['0004'],active=ACTIVE,input_sha256=INPUTS[0],blocks={'0004':sha(raw)},source_sha256='33e237b9e56c2af4ccc1098dcbebe18f7323b47bcd76025afc7892e28ec97aec',exact_sum_checks=N,terminal_parts=4,all_terminal_ids=terminal,independent_terminal_sum_checks=N),indent=2)+'\n')
    # Independently compare both orders and the accepted payload, at every coefficient.
    ghost_checks=literal_checks=0
    for col in range(2):
        left=shard(17317699772,f'{col}/',col,False);right=shard(17318400549,f'{col}/',col,False)
        accepted=shard(17317854006,f'right/{col}/',col,col==0)
        assert left==right==accepted;literal_checks+=2*N
        tables=[]
        for id,pre in [(17317699772,''),(17318400549,''),(17317854006,'right/')]:
            a=z[id];raw=a.read(f'{pre}ghost-{col}.txt');r=json.loads(a.read(f'{pre}{col}/shard.json'))
            assert sha(raw)==r['ghost_table_sha256'];lines=raw.decode().splitlines()
            assert lines[0]=='F4_WEIGHT_GHOST_V1 0005 0006 1 28' and len(lines)==29
            tab={int(k):F(v) for k,v in (line.split() for line in lines[1:])};assert len(tab)==28
            assert all(0<=k<2704 and tab[52*(k%52)+k//52]==v for k,v in tab.items())
            tables.append(tab)
        assert tables[0]==tables[1]==tables[2];ghost_checks+=56
    shard(17313517583,'right/0/')
    missing=sorted(set(ACTIVE)-set(blocks));assert missing==['0013','0022'] and len(blocks)==33
    partial=summation([blocks[k] for k in sorted(blocks)])
    (out/'PARTIAL_NOT_RHS.txt').write_bytes(encode(partial))
    receipt=dict(complete_0004_block_sha256=hashes['0004'],complete_0004_nonzero=sum(bool(x) for x in total),terminal_sum_checks=N,terminal_stdout_checks=4*N,ghost_comparisons=ghost_checks,literal_comparisons=literal_checks,partial_blocks=33,partial_block_entries=33*N,missing=missing,partial_sum_checks=N,partial_sum_sha256=sha(encode(partial)),partial_nonzero=sum(bool(x) for x in partial),partial_column_denominators=[str(lcm(*(x.denominator for x in partial[j::5]))) for j in range(5)],block_hashes=hashes,score_credit=0)
    print(json.dumps(receipt,indent=2))
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]))
