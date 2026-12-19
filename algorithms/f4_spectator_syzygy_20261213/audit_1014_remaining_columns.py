"""Independent complete arithmetic audit of the disjoint 1014/1 and 1014/2 archives. No new Casimir evaluation or membership claim."""
import sys, json, hashlib, math, zipfile
from pathlib import Path
from fractions import Fraction
from collections import Counter
from itertools import product, combinations
sys.set_int_max_str_digits(0)
COLUMN=int(sys.argv[1]); assert COLUMN in (1,2)
PIN_TABLE={
    1: {
        17178435912:'39de4f6b9a5bc72c4a3505a46a623ec56825a3bc79c9fd244ce8f208347154cb',
        17212356680:'5dbb96b4104821ed3abfbe0b7c050bfc78e78a1b46ab81126b929b1430a2baf9',
        17228446070:'6abbb95c705da36e9e1240a913c29723c27d1bc3416bb8721fef53028909a900',
        17213616055:'0cdaed8c736d35a35f9d310bb53f796ac28f7ed42b2e8347e61b11c790d663c9',
        17214623418:'1776bf2f0d84e0c729de80af71941b9e35442e2c8506360b286781ee77b55e51',
        17219359677:'e7337731cf364ad80d72573e8113e2f038c5d03f86b5ea4d1d264532025f8a00',
        17237403045:'d1fb583bc473a6b6c6c1f17125042591999e232350c422d033b6b13ece65598a',
        17225071725:'ce4d402ecf5feb4fcaf58f79c2d4598b2464b71045863f50fd75ccb41b72f33d',
        17226063682:'f93306df65f89757f46fa92ad3bdaecb66ebd690a99ec307a1804dbe42c3b4ce',
        17225992954:'c84e918268e2aaad6c4a37694ff91532d4960edf8007aa312de5c39140d4641f',
        17230005935:'d3adbe3a52ad9d01c3523079c34d32b12963981804a5d02fae21b682bef74a82',
        17231084899:'094adc9530466650018b943579256c047b32a3974b90fd57a5b00b56c9fe0053',
        17237377533:'3b9b4033754947aeae1601a9eae2ac13d75eeb2ed7fe87ad83a51a50286b1feb',
        17229423351:'c78bbf8c9dc872ab29735e23c4720910a672743e1c0fe84b1256ba484170a502',
        17231665879:'9808218b8916e64bd838727bb02ca00e53120e51e5a7967086bc8d64c654bd09',
        17229729040:'5d0c8f2d102d759cc947f2eeabdb101aea14c582b0599ef3a9fcca30aa2543c0',
    },
    2: {
        17191659585:'2384bcb1fd192550724a8958c399806690fdc3a11d8ab0f6b51f6e8ff718aa8c',
        17232670611:'493a65d6220a08be13172d96d4b2925a7a7d150c8917dc6cd169c7e1722287e6',
        17249116453:'62450df7b5250acc49306deee6643191e3feee30a29e08b4e536dcec4b303a6d',
        17231058757:'a62c35d09ab62204c032cca2e19bc01b83790ed947ac3313758820a51edbe9f6',
        17234857688:'515f1417b6750a440dae13eb029e2c8254e4e93439df35806e88c6da0e58940c',
        17238869023:'793cf576667ad267db87a54ae0d8d393d65cf3fccc57c7758563b45f1ea1246d',
        17262478893:'6220db9dbb82ac6a12df03b2ffcffdd48c537db1593fa37a9b293b62cae9cbc5',
        17243605508:'656e7ed86f9b05e0ab056c97730c0106616f52c7124b2397cbf47ca15c66274c',
        17244988952:'96b8345623c080579502fa62085866531189b1b073ffb55f305e15fca481d983',
        17243397921:'7c34d108e5be0e84fca92801f1892ca0fc3eb20101f8dc8dc1309c3934e8bb94',
        17246979463:'e27551bc411728f627a5155c21233dd612397e8bfe811c46208233d0536ec664',
        17251664034:'9e0265e8facaf0c0a75b386c8a61c0c8c15923c0d41774f6bbab1e5543790b0e',
        17257579085:'1e881c0ba1e1562d0b1742ac81ec756825a8e6daaa65901ea9be2601e224c104',
        17249477653:'1716ea8cde4f81e38ce0ac6b0074d67896ad21b465dab334e50548032ae9f092',
        17249379697:'e2a538bf8be4f806113566e736835699cca4b5c2b1eb195485b31f9d2c449454',
        17250574366:'4ce3edacc3b44bed2d81065eb9d17f312436c6a3f123eeaf489c4f6c4e6fd470',
    },
}
PINS=PIN_TABLE[COLUMN]
OLD={1:17178435912,2:17191659585}[COLUMN]
TERMS={1:12710,2:12706}[COLUMN]
LABELS='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
INPUT={1:'5d4ddb39420f3d09dfbfe131308032fd1f70f854ae313316e9e81bcd61e7e7d1',2:'04516ff3cdfda75fc7f53027ec2e55f972158950232f957404ec1e1146ac5e01'}[COLUMN]
N=5482
sha=lambda b:hashlib.sha256(b).hexdigest()
def parse(raw, label=None):
    lines=raw.decode().splitlines()
    if label is not None: assert lines.pop(0)==f'{label} {N}'
    assert len(lines)==N
    out=[]
    for line in lines:
        row=line.split(); assert len(row)==5
        for v in row:
            n,_,d=v.partition('/'); n,d=int(n),int(d or '1')
            assert d>0 and math.gcd(n,d)==1
            out.append((n,d))
    return out
def main(directory):
    blocks={}; hashes={}; groups={}; checks=0
    for aid,pin in PINS.items():
        path=directory/f'github-actions-artifact-{aid}.zip'
        assert sha(path.read_bytes())==pin
        with zipfile.ZipFile(path) as z:
            old=aid==OLD; prefix='factor-checkpoints/' if old else ''
            assert z.read(prefix+'input.sha256').decode().strip()==INPUT
            if old:
                raw=z.read(prefix+'input.txt'); assert sha(raw)==INPUT
                lines=raw.decode().splitlines(); assert int(lines[0])==TERMS
                assert Counter(l.split()[0] for l in lines[TERMS+1:])=={'F':5295,'M':187}
                expected=LABELS[:13]
            else:
                rec=json.loads(z.read('shard.json')); assert rec['column']==COLUMN and rec['active']==LABELS and rec['input_sha256']==INPUT
                assert rec['exact_sum_checks']==N*5 and rec['group'] not in groups
                expected=rec['selected']; groups[rec['group']]=aid
            names={x[len(prefix)+6:-4] for x in z.namelist() if x.startswith(prefix+'block-') and x.endswith('.txt')}
            assert names==set(expected) and not names.intersection(blocks)
            log=z.read(prefix+'stderr.txt').decode().splitlines()
            assert {x.split()[1] for x in log if x.startswith('BLOCK_COMPLETE ')}==names
            for label in sorted(names):
                data=z.read(prefix+'block-'+label+'.txt'); hashes[label]=sha(data)
                if not old: assert hashes[label]==rec['blocks'][label]
                blocks[label]=parse(data,label)
            if not old:
                claimed=parse(z.read('stdout.txt'))
                for i,(n,d) in enumerate(claimed):
                    terms=[blocks[s][i] for s in sorted(names)]
                    D=math.lcm(d,*(v for _,v in terms))
                    assert sum(u*(D//v) for u,v in terms)==n*(D//d)
                    checks+=1
    assert set(blocks)==set(LABELS) and len(groups)==15
    # Enumerate all ordered mark pairs; no native unknown is removed.
    roots=[tuple(a if k==i else 0 for k in range(4)) for i in range(4) for a in (-2,2)]
    roots += [tuple(a if k==i else b if k==j else 0 for k in range(4)) for i,j in combinations(range(4),2) for a,b in product((-2,2),repeat=2)]
    roots += list(product((-1,1),repeat=4)); assert len(set(roots))==48
    W=roots+[(0,0,0,0)]*4
    counts=Counter(tuple(a+b for a,b in zip(x,y)) for x,y in product(W,repeat=2)); assert sum(counts.values())==2704
    def eu(s):
        a,b,c,d=map(int,s); return 2*d+2*a+4*b+3*c,2*a+2*b+c,2*b+c,c
    support={s:counts[tuple(a-b for a,b in zip(eu(s),eu('1014')))] for s in LABELS}
    assert sum(not v for v in support.values())==15
    for s,c in support.items():
        if not c: assert all(n==0 for n,d in blocks[s])
    # Full sum computed twice: common-denominator integers versus Fraction.
    digest=hashlib.sha256(); nonzero=[0]*5; den=[1]*5; maxbits=[0]*5; row=[]
    for i in range(N*5):
        terms=[blocks[s][i] for s in LABELS]; D=math.lcm(*(d for n,d in terms)); v=sum(n*(D//d) for n,d in terms)
        g=math.gcd(v,D); result=Fraction(v//g,D//g)
        assert result==sum((Fraction(n,d) for n,d in reversed(terms)),Fraction(0))
        k=i%5; nonzero[k]+=bool(result); den[k]=math.lcm(den[k],result.denominator); maxbits[k]=max(maxbits[k],abs(result.numerator).bit_length())
        row.append(str(result))
        if k==4: digest.update((' '.join(row)+'\n').encode()); row=[]
    return dict(scope='Complete 1014/'+str(COLUMN)+' additive factor sum, not native RHS or affine membership',archive_sha256=PINS,block_sha256=hashes,groups=groups,input_sha256=INPUT,queries=N,old_columns=5,block_entries=len(blocks)*N*5,shard_sum_checks=checks,full_sum_checks=N*5,full_sum_sha256=digest.hexdigest(),nonzero_by_column=nonzero,common_denominator_bits=[d.bit_length() for d in den],max_numerator_bits=maxbits,zero_support_blocks=[s for s in LABELS if not support[s]],score_credit=0)
if __name__=='__main__':
    if sys.argv[2]=='--pins': print(*PINS)
    elif sys.argv[2]=='--old': print(OLD)
    else: print(json.dumps(main(Path(sys.argv[2])),indent=2,sort_keys=True))
