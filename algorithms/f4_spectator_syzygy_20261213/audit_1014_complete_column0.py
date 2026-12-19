"""Independent exact sum of every recovered 1014/0 additive block; not an RHS or membership certificate."""
import sys, json, hashlib, math, zipfile
from pathlib import Path
from fractions import Fraction
from collections import Counter
from itertools import product, combinations
sys.set_int_max_str_digits(0)
PINS = {
17176159689:'93f6dfd0a5bff6c6df13610bd63fed4fc2fb21a4cfd32ff7d5c758473a7307ab',
17221176044:'68bfc73c1366c944a9cc78cb7fdd12c212fbccb1dc0500d49c46c5de6df09eee',
17215104540:'4c611abc3c74a0e62bc8976dce3eff4381dce6b88d5dbb44d1d27b37d2f9260d',
17213005341:'414902ba9c5cf300307fac2085ab0ecfce0c9520ca089eca2eb7f978db95d0e8',
17212991122:'f57a31205190abfac4248402bae43925ee0149cdbab40dcaef9e8d4ca507fc3c',
17211474617:'f7cd222df18eca06869220f3c8c4bbafde048dba945671d03ce8e9ead32b9918',
17211403495:'112335bddd8f49af8ea4dacf424d2fb7df8de231f1d90083de67fbcfc9c65aee',
17210917882:'b62dc5cea019b40767dd9ffc5dbb0dc604b2ad373ebd650cff89ae787470a7d9',
17207062724:'4a577fae90f3199f8e08acb02d284892c5e023914a611fab9b49726719afb603',
17206713811:'49a274d117fdbdcaaeaa1b39fe42f677b8bc4ca952fa0ea87396ad2baf29425c',
17205000039:'6ec0edb8ea919821beef3a41464c381cc9d37ee44a6336b66443db6a6e89552c',
17202504837:'349fc2f480811270f28da56c39a1cbb20e0005c333bebf04f2863a55dbdd7804',
17201998927:'f2783c8986e0a8b87e7fb5a292058d8709be9e5c725f218843935f7a0caffc09',
17200292724:'ee4a33ea6a9d9a14f1400e835dc4b262306536d2466833bd55da3349364c4644',
17200176132:'ddb62b60602c526a4a44c873ec2c1f85cea22de83ca47739445ceb58e6e2a75b',
17199365543:'760ee731ff231d2d6f9533e361d84c0930355bb0bca97bdb216f1519d61fe9e0',
}
LABELS='0000 0002 0003 0004 0005 0006 0013 0020 0021 0022 0040 0110 0111 0112 0200 0201 0202 1010 1011 1012 1013 1021 1101 1102 1110 1111 2000 2001 2002 2003 2004 2011 2020 3001 3010'.split()
INPUT='5b14074d3146febf98d9c914e254d620db4e61a55ad1a9ae1bd692ac07a115c4'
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
            old=aid==17176159689; prefix='factor-checkpoints/' if old else ''
            assert z.read(prefix+'input.sha256').decode().strip()==INPUT
            if old:
                raw=z.read(prefix+'input.txt'); assert sha(raw)==INPUT
                lines=raw.decode().splitlines(); assert lines[0]=='12708'
                assert Counter(l.split()[0] for l in lines[12709:])=={'F':5295,'M':187}
                expected=LABELS[:13]
            else:
                rec=json.loads(z.read('shard.json')); assert rec['column']==0 and rec['active']==LABELS and rec['input_sha256']==INPUT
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
    return dict(scope='Complete 1014/0 additive factor sum, not native RHS or affine membership',archive_sha256=PINS,block_sha256=hashes,groups=groups,input_sha256=INPUT,queries=N,old_columns=5,block_entries=len(blocks)*N*5,shard_sum_checks=checks,full_sum_checks=N*5,full_sum_sha256=digest.hexdigest(),nonzero_by_column=nonzero,common_denominator_bits=[d.bit_length() for d in den],max_numerator_bits=maxbits,zero_support_blocks=[s for s in LABELS if not support[s]],score_credit=0)
if __name__=='__main__': print(json.dumps(main(Path(sys.argv[1])),indent=2,sort_keys=True))
